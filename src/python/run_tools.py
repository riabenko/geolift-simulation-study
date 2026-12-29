#!/usr/bin/env python3
"""
Main analysis runner — runs CausalPy, GeoLift, and Google MM on all panels.

Usage: python src/python/run_tools.py [--tools geolift_iid,...] [--workers N]
                                       [--panels-dir panels]

  --tools       comma-separated subset of: causalpy, google_mm, geolift,
                geolift_jackknife, geolift_iid, geolift_block_placebo_ar,
                causalimpact, synthdid (default: all)
  --workers     panels processed in parallel (default 1). With several,
                run CausalPy and synthdid on their own: their fits then get
                a process each.
  --panels-dir  where generate_panels.R wrote the panels (default panels/)
  --results-file  JSONL to append to (default results/raw/results.jsonl)
  --scenarios   comma-separated subset of scenarios (default: all found)
  --config      tool settings (default config/tools.yaml)
  --max-iteration  run only panels 1..N (default: every panel found)
  --alpha-grid-file  CSV to append each fit's interval at the alphas in
                ALPHA_GRID to (GeoLift methods, CausalImpact, CausalPy; the
                other tools' intervals can be rescaled from their results)
  --require-alpha-grid  also run fits whose result is stored but whose
                alpha grid is not; the stored result is kept

Expects:
  panels/{scenario}/metadata.json       (from generate_panels.R)
  panels/{scenario}/{effect}/panel_*.parquet
  config/tools.yaml                     (tool configurations)
  src/R/run_geolift.R                   (GeoLift CLI wrapper)

Output: results/raw/results.jsonl       (append-mode, one JSON object per line)
"""

from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import subprocess
import sys
import threading
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import yaml

from src.python.compute_att import check_coverage, compute_true_att
from src.python.data_converters import (
    to_causalpy_format,
    to_geolift_format,
    to_google_mm_format,
)

# CausalPy / Google MM are imported lazily so that a run limited to the R tools
# (e.g. --tools geolift_iid) works without the PyMC / matched_markets stack.

# GeoLift variants: same model as `geolift`, different CI method. Each has its
# own section in config/tools.yaml (ci_method, alpha, conformal_type). All run on geoliftlocal.
GEOLIFT_VARIANTS = ["geolift_jackknife", "geolift_iid"]

# Other synthetic-control tools, which take the long panel. synthdid runs in
# Python (run_synthdid.py). The others are R wrapper scripts with a section in
# config/tools.yaml (script, alpha, r_lib, extra_args): geolift_block_placebo_ar
# is GeoLift's ASCM fit on rescaled controls with a block placebo interval.
SC_TOOLS = ["synthdid", "geolift_block_placebo_ar"]

ALL_TOOLS = [
    "causalpy", "google_mm", "geolift", *GEOLIFT_VARIANTS, "causalimpact",
    *SC_TOOLS,
]

_append_lock = threading.Lock()

# Alphas in --alpha-grid-file: 0.005, 0.01, ..., 0.3
ALPHA_GRID = [round(0.005 * i, 3) for i in range(1, 61)]
ALPHA_GRID_TOOLS = ["causalpy", "geolift", *GEOLIFT_VARIANTS, "causalimpact",
                    "geolift_block_placebo_ar"]


# ── Helpers ────────────────────────────────────────────────────


def load_completed_keys(jsonl_path: Path) -> set[tuple]:
    """Scan existing JSONL for crash recovery.

    Returns set of (scenario, effect_label, iteration, tool_label) tuples
    already present in the results file.
    """
    keys = set()
    if not jsonl_path.exists():
        return keys
    with open(jsonl_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
                pt = r.get("posterior_type", "")
                tool_label = f"{r['tool']}_{pt}" if pt else r["tool"]
                keys.add((r["scenario"], r["effect_label"], r["iteration"], tool_label))
            except (json.JSONDecodeError, KeyError):
                continue
    return keys


def discover_scenarios(panels_dir: Path) -> list[dict]:
    """Find all scenario metadata.json files, sorted by scenario ID."""
    scenarios = []
    for meta_path in sorted(panels_dir.glob("*/metadata.json")):
        with open(meta_path) as f:
            scenarios.append(json.load(f))
    return scenarios


def serialize_for_json(obj: dict) -> dict:
    """Convert numpy types to JSON-safe Python natives. NaN → null."""
    cleaned = {}
    for k, v in obj.items():
        if isinstance(v, np.integer):
            cleaned[k] = int(v)
        elif isinstance(v, np.floating):
            cleaned[k] = None if np.isnan(v) else float(v)
        elif isinstance(v, np.bool_):
            cleaned[k] = bool(v)
        elif isinstance(v, float) and np.isnan(v):
            cleaned[k] = None
        else:
            cleaned[k] = v
    return cleaned


def append_result(result: dict, jsonl_path: Path):
    """Append one result as a JSONL line. Flushes immediately for crash safety."""
    cleaned = serialize_for_json(result)
    with _append_lock:
        with open(jsonl_path, "a") as f:
            f.write(json.dumps(cleaned) + "\n")
            f.flush()


def rscript_cmd(script: str, alpha_grid: bool) -> list[str]:
    """Rscript command for a wrapper, optionally with its interval at every ALPHA_GRID alpha."""
    cmd = [script]
    if alpha_grid:
        cmd = ["src/R/with_alpha_grid.R", ",".join(map(str, ALPHA_GRID)), *cmd]
    return ["Rscript", *cmd]


class RWorkers:
    """R sessions that stay open for many fits (src/R/worker.R).

    run() takes a command from rscript_cmd() and does what subprocess.run()
    would, without starting R and loading the packages for every fit. As many
    sessions are opened as there are calls at the same time. A session only gets
    calls of the same scripts and R library: with_alpha_grid.R changes functions
    of the package it is used with.
    """

    def __init__(self):
        self._idle, self._all, self._lock = {}, [], threading.Lock()

    @staticmethod
    def _kind(cmd):
        lib = cmd[cmd.index("--lib") + 1] if "--lib" in cmd else None
        return (*[a for a in cmd if a.endswith(".R")], lib)

    def _take(self, kind):
        with self._lock:
            idle = self._idle.setdefault(kind, [])
            while idle:
                worker = idle.pop()
                if worker.poll() is None:
                    return worker
            worker = subprocess.Popen(
                ["Rscript", "src/R/worker.R"], text=True,
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            )
            self._all.append(worker)
            return worker

    def run(self, cmd: list[str], timeout: float) -> bool:
        """Run one command in an open session. False if it failed."""
        kind = self._kind(cmd)
        worker = self._take(kind)
        late = threading.Event()

        def stop():
            late.set()
            worker.kill()

        timer = threading.Timer(timeout, stop)
        timer.start()
        try:
            worker.stdin.write(json.dumps(cmd[1:]) + "\n")
            worker.stdin.flush()
            for line in worker.stdout:
                if line.startswith("WORKER_DONE"):
                    break
            else:   # the session ended
                line = ""
        except BrokenPipeError:
            line = ""
        finally:
            timer.cancel()
        if late.is_set():
            raise subprocess.TimeoutExpired(cmd, timeout)
        if line:
            with self._lock:
                self._idle[kind].append(worker)
        return line.split() == ["WORKER_DONE", "ok"]

    def close(self):
        for worker in self._all:
            if worker.poll() is None:
                worker.stdin.close()   # worker.R ends when its input does
                worker.wait()


r_workers = RWorkers()


def open_ends(result: dict) -> dict:
    """Marks of a GeoLift interval without a limit on a side (its bound is null)."""
    return {k: True for k in ("ci_open_lower", "ci_open_upper") if result.get(k)}


def covers(result: dict, true_value: float) -> bool:
    """check_coverage() of a GeoLift interval; an open end covers everything on its side."""
    lower, upper = result.get("ci_lower_level"), result.get("ci_upper_level")
    if result.get("ci_open_lower"):
        lower = -np.inf
    if result.get("ci_open_upper"):
        upper = np.inf
    if lower is None or upper is None:
        return False
    return check_coverage(lower, upper, true_value)


def load_alpha_grid_keys(path: Path | None) -> set[tuple]:
    """(scenario, effect_label, iteration, tool) of the rows in an alpha grid file."""
    if path is None or not path.exists():
        return set()
    with open(path) as f:
        rows = [line.split(",", 4)[:4] for line in f if line.endswith("\n")][1:]
    return {(r[0], r[1], int(r[2]), r[3]) for r in rows}


def append_alpha_grid(key: tuple, grid: dict | None, path: Path):
    """Append one fit's bounds (level scale) and significance per ALPHA_GRID alpha.

    A failed fit gets empty bounds, so that it is not run again each time. The
    end of an interval without a limit on that side is -inf or inf.
    """
    n = len(ALPHA_GRID)
    grid = grid or {"lower": [None] * n, "upper": [None] * n, "significant": [None] * n}
    cells = [*key]
    for name in ("lower", "upper", "significant"):
        cells += ["" if v is None else f"{float(v):.10g}" for v in grid[name]]
    with _append_lock:
        new = not path.exists()
        with open(path, "a") as f:
            if new:
                names = [f"{p}_{a}" for p in ("lower", "upper", "sig") for a in ALPHA_GRID]
                f.write(",".join(["scenario", "effect_label", "iteration", "tool", *names]) + "\n")
            f.write(",".join(map(str, cells)) + "\n")
            f.flush()


def run_causalpy_with_grid(**kwargs) -> tuple[list, dict | None]:
    """run_causalpy(), plus its HDI and significance at every ALPHA_GRID alpha.

    run_causalpy() passes its posterior ATT draws to arviz.hdi(), first as a
    share of the counterfactual (used for significance), then on the level
    scale (used for coverage). They are picked up there, so its code and
    results stay as they are. Needs a single posterior type.
    """
    from src.python import run_causalpy as module
    if len(kwargs["config"]["posteriors"]) != 1:
        sys.exit("The alpha grid needs a single CausalPy posterior type")
    az, me, draws = module.az, threading.get_ident(), []

    class _Arviz:
        def __getattr__(self, name):
            return getattr(az, name)

        @staticmethod
        def hdi(x, *args, **kw):
            if threading.get_ident() == me:
                draws.append(np.asarray(x))
            return az.hdi(x, *args, **kw)

    module.az = _Arviz()
    try:
        results = module.run_causalpy(**kwargs)
    finally:
        module.az = az
    if len(draws) != 2:
        return results, None
    pct, level = ([az.hdi(x, hdi_prob=1 - a) for a in ALPHA_GRID] for x in draws)
    return results, {
        "lower": [float(b[0]) for b in level], "upper": [float(b[1]) for b in level],
        "significant": [int(b[0] > 0 or b[1] < 0) for b in pct],
    }


def _start_causalpy_worker(numbers):
    """Give a CausalPy worker process its own PyTensor compile cache.

    The caches are kept, so only the first run with a worker number compiles
    from scratch.
    """
    cache = Path.home() / ".pytensor" / f"run_tools_worker_{numbers.get()}"
    flags = [f for f in os.environ.get("PYTENSOR_FLAGS", "").split(",") if f]
    os.environ["PYTENSOR_FLAGS"] = ",".join([*flags, f"base_compiledir={cache}"])

    _exit_with_parent()


def _exit_with_parent():
    """Don't outlive run_tools.py if it gets killed."""
    parent = os.getppid()

    def watch():
        while os.getppid() == parent:
            time.sleep(1)
        os._exit(1)

    threading.Thread(target=watch, daemon=True).start()


def _fit_causalpy(kwargs, grid):
    """One CausalPy fit in a worker process, its chains one after another."""
    from src.python.run_causalpy import run_causalpy
    config = kwargs["config"]
    kwargs = {**kwargs, "config": {**config, "sampler": {**config["sampler"], "cores": 1}}}
    results, alphas = (
        run_causalpy_with_grid(**kwargs) if grid else (run_causalpy(**kwargs), None)
    )
    # Plain objects, so that the main process needn't import CausalPy
    return [SimpleNamespace(**asdict(r)) for r in results], alphas


def _one_thread_per_worker():
    # Read when a worker loads NumPy or diff-diff, so set them before the workers start
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
        os.environ[name] = "1"


def _fit_synthdid(kwargs):
    """One synthdid fit, in a worker process or in this one."""
    from src.python.run_synthdid import run_synthdid
    return run_synthdid(**kwargs)


def synthdid_pool(workers: int) -> ProcessPoolExecutor:
    """Processes that stay open and each run one synthdid fit at a time on one core."""
    _one_thread_per_worker()
    return ProcessPoolExecutor(
        workers, mp_context=multiprocessing.get_context("spawn"),
        initializer=_exit_with_parent,
    )


def causalpy_pool(workers: int) -> ProcessPoolExecutor:
    """Processes that each run one CausalPy fit at a time on one core.

    Fits can't run in threads of one process: PyMC forks it for every chain,
    which can deadlock next to other threads.
    """
    _one_thread_per_worker()
    context = multiprocessing.get_context("spawn")
    numbers = context.Queue()
    for i in range(workers):
        numbers.put(i + 1)
    return ProcessPoolExecutor(
        workers, mp_context=context,
        initializer=_start_causalpy_worker, initargs=(numbers,),
    )


def run_geolift_subprocess(
    geolift_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    alpha: float = 0.05,
    method: str = "conformal",
    lib: str | None = None,
    seed: int | None = None,
    conformal_type: str | None = None,
    alpha_grid: bool = False,
) -> dict:
    """Run GeoLift via src/R/run_geolift.R, in an R session that stays open.

    method="conformal" (default) is the original study setting; "jackknife+"
    is the other CI variant.
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        geolift_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name

    output_path = input_path.replace(".csv", "_result.json")

    try:
        cmd = [
            *rscript_cmd("src/R/run_geolift.R", alpha_grid),
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(alpha),
        ]
        if method != "conformal":
            cmd.extend(["--method", method])
        if lib:
            cmd.extend(["--lib", lib])
        if seed is not None:
            cmd.extend(["--seed", str(seed)])
        if conformal_type:
            cmd.extend(["--conformal_type", conformal_type])
        if not r_workers.run(cmd, timeout=300) or not os.path.exists(output_path):
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }

        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


def run_r_sc_subprocess(
    long_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    cfg: dict,
    seed: int | None = None,
    alpha_grid: bool = False,
) -> dict:
    """Run an R synthetic-control wrapper (e.g. block placebo) in an R session that stays open."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        long_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name
    output_path = input_path.replace(".csv", "_result.json")
    try:
        cmd = [
            *rscript_cmd(cfg["script"], alpha_grid),
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(cfg["alpha"]),
        ]
        if cfg.get("r_lib"):
            cmd.extend(["--lib", cfg["r_lib"]])
        if seed is not None:
            cmd.extend(["--seed", str(seed)])
        for k, v in (cfg.get("extra_args") or {}).items():
            cmd.extend([f"--{k}", str(v)])
        if not r_workers.run(cmd, timeout=1800) or not os.path.exists(output_path):
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }
        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


def run_causalimpact_subprocess(
    ci_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    ci_config: dict,
    iteration: int = None,
    alpha_grid: bool = False,
) -> dict:
    """Run CausalImpact via src/R/run_causalimpact.R, in an R session that stays open."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        ci_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name

    output_path = input_path.replace(".csv", "_result.json")

    try:
        alpha = ci_config["alpha"]
        nseasons = ci_config["model_args"]["nseasons"]
        niter = ci_config["model_args"].get("niter", 1000)
        prior_level_sd = ci_config["model_args"].get("prior_level_sd", 0.01)

        cmd = [
            *rscript_cmd("src/R/run_causalimpact.R", alpha_grid),
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(alpha),
            "--nseasons", str(nseasons),
            "--niter", str(niter),
            "--prior_level_sd", str(prior_level_sd),
        ]
        if iteration is not None:
            cmd.extend(["--seed", str(iteration)])
        if not r_workers.run(cmd, timeout=300) or not os.path.exists(output_path):
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }

        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


# ── Per-panel runner ───────────────────────────────────────────


def run_panel(
    panel_path: Path,
    scenario: str,
    effect_label: str,
    effect_pct: float,
    iteration: int,
    treatment_start: int,
    treatment_end: int,
    completed: set[tuple],
    jsonl_path: Path,
    cp_config: dict,
    mm_config: dict,
    gl_alpha: float,
    ci_config: dict,
    variant_configs: dict[str, dict] | None = None,
    sc_configs: dict[str, dict] | None = None,
    tools: set[str] | None = None,
    grid_path: Path | None = None,
    grid_done: set[tuple] | None = None,
    require_grid: bool = False,
    cp_pool: ProcessPoolExecutor | None = None,
    sd_pool: ProcessPoolExecutor | None = None,
):
    """Run all tools on one panel. Skips tools already in completed set."""
    grid = grid_path is not None
    grid_done = set() if grid_done is None else grid_done

    def needs_fit(key, tool=None):
        """Not stored yet, or (with --require-alpha-grid) stored without its alpha grid."""
        return key not in completed or (
            require_grid and tool in ALPHA_GRID_TOOLS
            and (scenario, effect_label, iteration, tool) not in grid_done
        )

    def store(result, key, tool, alpha_grid=None):
        # Grid first: a stored result then always has its grid
        gkey = (scenario, effect_label, iteration, tool)
        if grid and tool in ALPHA_GRID_TOOLS and gkey not in grid_done:
            append_alpha_grid(gkey, alpha_grid, grid_path)
            grid_done.add(gkey)
        if key not in completed:
            append_result(result, jsonl_path)
            completed.add(key)

    tools = set(ALL_TOOLS) if tools is None else tools
    df = pd.read_parquet(panel_path)
    treated_units = df[df["treated"]]["geo"].unique().tolist()
    true_att_level, true_att_pct, true_cf_mean = compute_true_att(
        df, treated_units, treatment_start
    )

    # Prepare tool-specific data formats
    wide_df = to_causalpy_format(df)
    mm_df = to_google_mm_format(df, treated_units, treatment_start)
    geolift_df = to_geolift_format(df)
    ci_df = df[["geo", "date", "Y"]].copy()

    # Check which tools still need to run (derive CausalPy keys from config)
    cp_keys = [
        (scenario, effect_label, iteration, f"causalpy_{pt}")
        for pt in cp_config["posteriors"]
    ]
    gl_key = (scenario, effect_label, iteration, "geolift")
    mm_key = (scenario, effect_label, iteration, "google_mm")
    ci_key = (scenario, effect_label, iteration, "causalimpact")

    need_cp = "causalpy" in tools and any(needs_fit(k, "causalpy") for k in cp_keys)
    need_gl = "geolift" in tools and needs_fit(gl_key, "geolift")
    need_variants = [
        v for v in GEOLIFT_VARIANTS
        if v in tools and needs_fit((scenario, effect_label, iteration, v), v)
    ]
    need_sc = [
        t for t in SC_TOOLS
        if t in tools and needs_fit((scenario, effect_label, iteration, t), t)
    ]
    need_mm = "google_mm" in tools and mm_key not in completed
    need_ci = "causalimpact" in tools and needs_fit(ci_key, "causalimpact")

    if not (need_cp or need_gl or need_variants or need_sc or need_mm or need_ci):
        return 0  # nothing to do

    # Run CausalPy and GeoLift concurrently (different resource pools:
    # CausalPy uses 4 MCMC chains on CPU, GeoLift is an R subprocess)
    cp_results = None
    gl_result = None

    variant_results = {}
    sc_results = {}

    def _run_cp():
        from src.python.run_causalpy import run_causalpy
        kwargs = dict(
            wide_df=wide_df, treated_units=treated_units,
            treatment_time=treatment_start,
            config=cp_config, iteration=iteration,
        )
        if cp_pool is not None:
            return cp_pool.submit(_fit_causalpy, kwargs, bool(grid)).result()
        return run_causalpy_with_grid(**kwargs) if grid else (run_causalpy(**kwargs), None)

    def _run_gl():
        return run_geolift_subprocess(
            geolift_df=geolift_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            alpha=gl_alpha, alpha_grid=grid,
        )

    def _run_variant(cfg):
        # Same settings as geolift apart from the CI method; seeded per
        # iteration (matters for iid conformal permutations).
        return run_geolift_subprocess(
            geolift_df=geolift_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            alpha=cfg["alpha"], method=cfg["ci_method"],
            lib=cfg.get("r_lib"), seed=iteration,
            conformal_type=cfg.get("conformal_type"), alpha_grid=grid,
        )

    def _run_sc(tool):
        if tool == "synthdid":
            kwargs = dict(
                long_df=ci_df, treated_units=treated_units,
                treatment_start=treatment_start, treatment_end=treatment_end,
                config=sc_configs[tool],
            )
            if sd_pool is not None:
                return sd_pool.submit(_fit_synthdid, kwargs).result()
            return _fit_synthdid(kwargs)
        return run_r_sc_subprocess(
            long_df=ci_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            cfg=sc_configs[tool], seed=iteration,
            alpha_grid=grid and tool in ALPHA_GRID_TOOLS,
        )

    def _run_ci():
        return run_causalimpact_subprocess(
            ci_df=ci_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            ci_config=ci_config,
            iteration=iteration, alpha_grid=grid,
        )

    with ThreadPoolExecutor(
        max_workers=3 + len(GEOLIFT_VARIANTS) + len(SC_TOOLS)
    ) as pool:
        cp_future = pool.submit(_run_cp) if need_cp else None
        gl_future = pool.submit(_run_gl) if need_gl else None
        variant_futures = {
            v: pool.submit(_run_variant, variant_configs[v]) for v in need_variants
        }
        ci_future = pool.submit(_run_ci) if need_ci else None

        if cp_future:
            cp_results, cp_grid = cp_future.result()
        if gl_future:
            gl_result = gl_future.result()
        sc_futures = {t: pool.submit(_run_sc, t) for t in need_sc}
        for v, fut in variant_futures.items():
            variant_results[v] = fut.result()
        for t, fut in sc_futures.items():
            sc_results[t] = fut.result()
        ci_result_raw = None
        if ci_future:
            ci_result_raw = ci_future.result()

    # Google MM is instant — run synchronously
    mm_result = None
    if need_mm:
        from src.python.run_google_mm import run_google_mm
        mm_result = run_google_mm(mm_df=mm_df, config=mm_config)

    # ── Write results (flush per tool for crash safety) ────────

    if cp_results:
        for cp_res in cp_results:
            tool_label = f"causalpy_{cp_res.posterior_type}"
            coverage = check_coverage(
                cp_res.ci_lower_level, cp_res.ci_upper_level, true_att_level
            )
            att_pct_unified = (
                cp_res.att_level / true_cf_mean
                if true_cf_mean != 0 else np.nan
            )
            store({
                "scenario": scenario, "effect_label": effect_label,
                "effect_pct": effect_pct, "iteration": iteration,
                "tool": "causalpy", "posterior_type": cp_res.posterior_type,
                "att_level": cp_res.att_level, "att_pct": att_pct_unified,
                "ci_lower": cp_res.ci_lower, "ci_upper": cp_res.ci_upper,
                "ci_lower_level": cp_res.ci_lower_level,
                "ci_upper_level": cp_res.ci_upper_level,
                "true_att_pct": true_att_pct, "true_att_level": true_att_level,
                "coverage": coverage,
                "significant": cp_res.significant,
                "converged": cp_res.converged,
                "rhat_max": cp_res.rhat_max,
                "ess_bulk_min": cp_res.ess_bulk_min,
                "ess_tail_min": cp_res.ess_tail_min,
                "n_divergences": cp_res.n_divergences,
                "runtime_seconds": cp_res.runtime_seconds,
            }, (scenario, effect_label, iteration, tool_label), "causalpy", cp_grid)

    if mm_result:
        coverage = check_coverage(
            mm_result.ci_lower_level, mm_result.ci_upper_level, true_att_level
        )
        att_pct_unified = (
            mm_result.att_level / true_cf_mean
            if true_cf_mean != 0 else np.nan
        )
        store({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "google_mm", "posterior_type": "",
            "att_level": mm_result.att_level, "att_pct": att_pct_unified,
            "ci_lower": mm_result.ci_lower, "ci_upper": mm_result.ci_upper,
            "ci_lower_level": mm_result.ci_lower_level,
            "ci_upper_level": mm_result.ci_upper_level,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": mm_result.significant,
            "r_squared": mm_result.r_squared,
            "durbin_watson": mm_result.durbin_watson,
            "runtime_seconds": mm_result.runtime_seconds,
        }, mm_key, "google_mm")

    if gl_result:
        gl_att_level = gl_result.get("att_level")
        gl_ci_lower_level = gl_result.get("ci_lower_level")
        gl_ci_upper_level = gl_result.get("ci_upper_level")
        coverage = (
            covers(gl_result, true_att_level)
            if gl_att_level is not None else False
        )
        att_pct_unified = (
            gl_att_level / true_cf_mean
            if gl_att_level is not None and true_cf_mean != 0 else np.nan
        )
        store({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "geolift", "posterior_type": "",
            "att_level": gl_att_level, "att_pct": att_pct_unified,
            "ci_lower": gl_result.get("ci_lower"),
            "ci_upper": gl_result.get("ci_upper"),
            "ci_lower_level": gl_ci_lower_level,
            "ci_upper_level": gl_ci_upper_level,
            **open_ends(gl_result),
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": gl_result.get("significant", False),
            "p_value": gl_result.get("p_value"),
            "runtime_seconds": gl_result.get("runtime_seconds", 0),
        }, gl_key, "geolift", gl_result.get("alpha_grid"))

    for variant, glb_result in {**variant_results, **sc_results}.items():
        glb_att_level = glb_result.get("att_level")
        glb_lo = glb_result.get("ci_lower_level")
        glb_hi = glb_result.get("ci_upper_level")
        coverage = (
            covers(glb_result, true_att_level)
            if glb_att_level is not None else False
        )
        att_pct_unified = (
            glb_att_level / true_cf_mean
            if glb_att_level is not None and true_cf_mean != 0 else np.nan
        )
        diag = glb_result.get("diagnostics") or {}
        store({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": variant, "posterior_type": "",
            "att_level": glb_att_level, "att_pct": att_pct_unified,
            "ci_lower": glb_result.get("ci_lower"),
            "ci_upper": glb_result.get("ci_upper"),
            "ci_lower_level": glb_lo,
            "ci_upper_level": glb_hi,
            **open_ends(glb_result),
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": glb_result.get("significant", False),
            "p_value": glb_result.get("p_value"),
            "ci_method": diag.get("ci_method"),
            "conformal_type": diag.get("conformal_type"),
            "ci_fallback_jackknife": diag.get("ci_fallback_jackknife"),
            "status": glb_result.get("status"),
            "error_message": glb_result.get("error_message"),
            "runtime_seconds": glb_result.get("runtime_seconds", 0),
        }, (scenario, effect_label, iteration, variant), variant, glb_result.get("alpha_grid"))

    if ci_result_raw:
        ci_att_level = ci_result_raw.get("att_level")
        ci_ci_lower_level = ci_result_raw.get("ci_lower_level")
        ci_ci_upper_level = ci_result_raw.get("ci_upper_level")
        coverage = (
            check_coverage(ci_ci_lower_level, ci_ci_upper_level, true_att_level)
            if ci_att_level is not None else False
        )
        att_pct_unified = (
            ci_att_level / true_cf_mean
            if ci_att_level is not None and true_cf_mean != 0 else np.nan
        )
        store({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "causalimpact", "posterior_type": "",
            "att_level": ci_att_level, "att_pct": att_pct_unified,
            "ci_lower": ci_result_raw.get("ci_lower"),
            "ci_upper": ci_result_raw.get("ci_upper"),
            "ci_lower_level": ci_ci_lower_level,
            "ci_upper_level": ci_ci_upper_level,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": ci_result_raw.get("significant", False),
            "runtime_seconds": ci_result_raw.get("runtime_seconds", 0),
        }, ci_key, "causalimpact", ci_result_raw.get("alpha_grid"))

    return 1  # work was done


# ── Main ───────────────────────────────────────────────────────


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tools", default=",".join(ALL_TOOLS))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--panels-dir", default="panels")
    parser.add_argument("--results-file", default="results/raw/results.jsonl")
    parser.add_argument("--scenarios", default="",
                        help="comma-separated subset, e.g. A1,A5 (default: all found)")
    parser.add_argument("--config", default="config/tools.yaml")
    parser.add_argument("--max-iteration", type=int, default=None,
                        help="run only panels 1..N (default: every panel found)")
    parser.add_argument("--alpha-grid-file", default=None,
                        help="CSV for each fit's interval at the alphas in ALPHA_GRID")
    parser.add_argument("--require-alpha-grid", action="store_true",
                        help="also run stored fits that have no alpha grid yet")
    cli = parser.parse_args()
    if cli.require_alpha_grid and not cli.alpha_grid_file:
        sys.exit("--require-alpha-grid needs --alpha-grid-file")
    grid_path = Path(cli.alpha_grid_file) if cli.alpha_grid_file else None
    tools = {t.strip() for t in cli.tools.split(",") if t.strip()}
    unknown = tools - set(ALL_TOOLS)
    if unknown:
        sys.exit(f"Unknown tools: {sorted(unknown)} (choose from {ALL_TOOLS})")

    panels_dir = Path(cli.panels_dir)
    jsonl_path = Path(cli.results_file)
    jsonl_path.parent.mkdir(parents=True, exist_ok=True)

    # Load tool configs once (avoids re-reading YAML per iteration)
    with open(cli.config) as f:
        tools_cfg = yaml.safe_load(f)
    cp_config = tools_cfg["causalpy"]
    mm_config = tools_cfg["google_mm"]
    gl_alpha = tools_cfg["geolift"]["alpha"]
    ci_config = tools_cfg["causalimpact"]
    variant_configs = {}
    for v in GEOLIFT_VARIANTS:
        if v not in tools:
            continue
        cfg = tools_cfg.get(v)
        if cfg is None:
            sys.exit(f"config/tools.yaml has no {v} section")
        if cfg.get("r_lib"):
            cfg = {**cfg, "r_lib": str(Path(cfg["r_lib"]).resolve())}
        variant_configs[v] = cfg
    sc_configs = {}
    for t in SC_TOOLS:
        if t not in tools:
            continue
        cfg = tools_cfg.get(t)
        if cfg is None:
            sys.exit(f"config/tools.yaml has no {t} section")
        if cfg.get("r_lib"):
            cfg = {**cfg, "r_lib": str(Path(cfg["r_lib"]).resolve())}
        sc_configs[t] = cfg

    # Crash recovery: scan existing JSONL for completed keys
    completed = load_completed_keys(jsonl_path)
    if completed:
        print(f"Crash recovery: {len(completed)} results already done, skipping")

    grid_done = load_alpha_grid_keys(grid_path)

    # Discover scenarios from metadata.json files
    scenarios = discover_scenarios(panels_dir)
    if cli.scenarios:
        keep = {s.strip() for s in cli.scenarios.split(",") if s.strip()}
        scenarios = [s for s in scenarios if s["scenario"] in keep]
    if not scenarios:
        print(f"No scenarios found in {panels_dir}/. Generate panels in the app first.")
        sys.exit(1)

    print(f"Scenarios: {[s['scenario'] for s in scenarios]}")
    print(f"Tools: {sorted(tools)}  workers: {cli.workers}")

    cp_pool = None
    if tools == {"causalpy"} and cli.workers > 1:
        cp_pool = causalpy_pool(cli.workers)
    sd_pool = None
    if tools == {"synthdid"} and cli.workers > 1:
        sd_pool = synthdid_pool(cli.workers)

    total_start = time.time()
    n_processed = 0

    for meta in scenarios:
        sc = meta["scenario"]
        t_start = meta["treatment_start"]
        t_end = meta["treatment_end"]

        print(f"\n=== {sc} (treatment: days {t_start}\u2013{t_end}) ===")

        for effect_label, effect_pct in meta["effect_sizes"].items():
            effect_dir = panels_dir / sc / effect_label
            panel_files = sorted(effect_dir.glob("panel_*.parquet"))
            if cli.max_iteration is not None:
                panel_files = [p for p in panel_files
                               if int(p.stem.split("_")[1]) <= cli.max_iteration]

            if not panel_files:
                print(f"  {effect_label}: no panels found")
                continue

            print(f"  {effect_label} ({effect_pct}): {len(panel_files)} panels")

            def _one(pf):
                iteration = int(pf.stem.split("_")[1])
                return run_panel(
                    panel_path=pf, scenario=sc,
                    effect_label=effect_label, effect_pct=float(effect_pct),
                    iteration=iteration,
                    treatment_start=t_start, treatment_end=t_end,
                    completed=completed, jsonl_path=jsonl_path,
                    cp_config=cp_config, mm_config=mm_config,
                    gl_alpha=gl_alpha, ci_config=ci_config,
                    variant_configs=variant_configs, sc_configs=sc_configs,
                    tools=tools, grid_path=grid_path, grid_done=grid_done,
                    require_grid=cli.require_alpha_grid,
                    cp_pool=cp_pool, sd_pool=sd_pool,
                )

            with ThreadPoolExecutor(max_workers=max(1, cli.workers)) as panel_pool:
                for did_work in panel_pool.map(_one, panel_files):
                    if did_work:
                        n_processed += 1
                        if n_processed % 10 == 0:
                            elapsed = time.time() - total_start
                            print(f"    {n_processed} panels ({elapsed:.0f}s)",
                                  flush=True)

    for pool in (cp_pool, sd_pool):
        if pool is not None:
            pool.shutdown()
    r_workers.close()
    elapsed = time.time() - total_start
    print(f"\nDone: {n_processed} panels in {elapsed:.0f}s")


if __name__ == "__main__":
    main()
