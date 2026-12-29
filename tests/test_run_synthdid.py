"""synthdid with one placebo fit per control market, and with several test markets."""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip("diff_diff")
from src.python.run_synthdid import run_synthdid  # noqa: E402


def panel(n_geos=8, days=40, effect=0.0):
    rng = np.random.default_rng(1)
    level = rng.uniform(50, 150, n_geos)
    y = level[:, None] + 3 * np.sin(np.arange(days)) + rng.normal(0, 2, (n_geos, days))
    y[0, 30:] += effect
    geo, date = np.meshgrid(np.arange(n_geos), np.arange(1, days + 1), indexing="ij")
    return pd.DataFrame({"geo": [f"City {g}" for g in geo.ravel()], "date": date.ravel(), "Y": y.ravel()})


def fit(df, treated=("City 0",)):
    return run_synthdid(df, list(treated), 31, 40, {"alpha": 0.05})


def test_an_added_effect_moves_only_the_estimate():
    a, b = fit(panel()), fit(panel(effect=25))
    assert a["status"] == b["status"] == "success"
    assert b["att_level"] - a["att_level"] == pytest.approx(25, abs=1e-6)
    assert b["ci_upper_level"] - b["ci_lower_level"] == pytest.approx(a["ci_upper_level"] - a["ci_lower_level"], abs=1e-6)
    assert b["significant"] and b == {**fit(panel(effect=25)), "runtime_seconds": b["runtime_seconds"]}


def test_same_numbers_as_the_r_package():
    # synthdid 70c1ce3 on this panel, its placebo fits run once per control
    r = fit(panel())
    se = (r["ci_upper_level"] - r["ci_lower_level"]) / 2 / 1.959963984540054
    assert r["att_level"] == pytest.approx(-0.4297221, abs=1e-6)
    assert se == pytest.approx(0.1075843, abs=1e-6)


def test_several_treated_markets():
    two = ["City 0", "City 1"]
    a, b = fit(panel(), two), fit(panel(), two)
    assert a["status"] == "success" and a["ci_lower_level"] < a["att_level"] < a["ci_upper_level"]
    assert b == {**a, "runtime_seconds": b["runtime_seconds"]}   # fixed seed


def test_as_many_treated_as_control_markets_is_an_error():
    assert fit(panel(), [f"City {i}" for i in range(4)])["status"] == "error"
