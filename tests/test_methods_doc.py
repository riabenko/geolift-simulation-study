"""METHODS.md, which the app shows under "Details", states the settings that are used."""
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).parent.parent
DOC = (ROOT / "METHODS.md").read_text(encoding="utf-8")
CONFIG = yaml.safe_load((ROOT / "config/tools.yaml").read_text())
SECTIONS = {s.split("\n", 1)[0]: s for s in DOC.split("\n## ")[1:]}


def test_geoliftlocal_version_and_commit():
    commit = re.search(r'GEOLIFTLOCAL_COMMIT <- "(\w{40})"', (ROOT / "environment/install_packages.R").read_text())[1]
    for name in ("METHODS.md", "README.md", "app/README.md"):
        assert re.findall(r"\b[0-9a-f]{40}\b", (ROOT / name).read_text(encoding="utf-8")) == [commit], name
    tools = [c for t, c in CONFIG.items() if t.startswith("geolift")]
    assert len(tools) == 4
    for c in tools:
        assert commit.startswith(c["commit"])
        assert f"geoliftlocal {c['version']}" in DOC


def test_alpha():
    app = (ROOT / "app" / "app.R").read_text(encoding="utf-8")
    default = float(re.search(r'numericInput\("alpha",.*?value = ([\d.]+)', app).group(1))
    lo, hi, step = (int(x) / 1000 for x in re.search(r"ALPHAS <- seq\((\d+), (\d+), by = (\d+)\) / 1000", app).groups())
    assert f"default alpha is {default:g} ({100 * (1 - default):g}% intervals)" in DOC
    assert f"from {lo:g} to {hi:g}, in steps of {step:g}" in DOC


def test_causalimpact():
    c, text = CONFIG["causalimpact"], SECTIONS["CausalImpact"]
    assert f"CausalImpact {c['version']}," in text
    assert f"{c['model_args']['nseasons']} seasons of {c['model_args']['season_duration']} day" in text
    assert f"{c['model_args']['niter']:,}, of which" in text
    assert f"`prior.level.sd` {c['model_args']['prior_level_sd']}:" in text


def test_causalpy():
    c, text = CONFIG["causalpy"], SECTIONS["CausalPy"]
    s, conv, retry = c["sampler"], c["convergence"], c["retry"]
    assert f"CausalPy {c['version']} " in text
    assert f"PyMC {c['dependencies']['pymc']} and ArviZ {c['dependencies']['arviz']}" in text
    assert f"{s['chains']} chains, each with {s['warmup']:,} warm-up and {s['draws']:,} kept draws; `target_accept` {s['target_accept']}" in text
    assert f"below {conv['rhat_pass']} and an effective sample size of at least {conv['ess_bulk_min']} (bulk) and {conv['ess_tail_min']} (tails)" in text
    assert f"up to {retry['max_retries']} more tries with {retry['rerun_draws_multiplier']} times the draws, and with `target_accept` {retry['rerun_target_accept']} if R-hat is {conv['rhat_rerun']} " in text


def test_tbr_and_synthetic_did():
    c, text = CONFIG["google_mm"], SECTIONS["TBR (Matched Markets)"]
    assert f"commit `{c['commit']}`" in text and f"| Tails | {c['tails']} |" in text
    assert ("Not used" in text) == (not c["use_cooldown"])
    assert f"diff-diff {CONFIG['synthdid']['version']}," in SECTIONS["Synthetic difference-in-differences"]


def test_python_versions():
    pins = dict(re.findall(r"^(\S+?)==(\S+)", (ROOT / "requirements.txt").read_text(), re.M))
    text = SECTIONS["Software versions"]
    assert f"| NumPy and pandas | {pins['numpy']} and {pins['pandas']} |" in text
    assert f"| Python | {'.'.join((ROOT / '.python-version').read_text().split('.')[:2])} |" in text
    deps = CONFIG["causalpy"]["dependencies"]
    assert pins["CausalPy"] == CONFIG["causalpy"]["version"] and pins["diff-diff"] == CONFIG["synthdid"]["version"]
    assert pins["pymc"] == deps["pymc"] and pins["arviz"] == deps["arviz"]


def test_days_blocks_and_refits():
    code = (ROOT / "src/R/generate_panels.R").read_text()
    default = {k: int(re.search(rf"^{k} <- (\d+)", code, re.M)[1]) for k in ("pre_days", "total_days")}
    pre, test = default["pre_days"], default["total_days"] - default["pre_days"]
    short = min(int(x) for x in re.findall(r"pre_days = (\d+)", code))   # A4
    assert f"over the {test} test days, from the {pre} days before the test ({short} in scenario A4)" in DOC
    block = {p: min(test, p // 6) for p in (pre, short)}   # geoliftlocal's rule
    text = SECTIONS["GeoLift · block placebo"]
    assert f"{block[pre]} days ({block[short]} in A4)" in text
    assert f"{pre - block[pre] + 1} ({short - block[short] + 1} in A4)" in text
    assert f"{pre} ({short} in A4)" in SECTIONS["GeoLift · jackknife+"]
