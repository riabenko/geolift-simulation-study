#!/usr/bin/env python3
"""
synthdid wrapper: synthetic difference-in-differences (Arkhangelsky et al. 2021).

Uses SyntheticDiD from the diff-diff package. Its estimates equal those of the
authors' R package synthdid, which this study used before.

Interval: ATT +/- z * placebo standard error. A placebo effect is the estimate
for a control market treated as if it were the test market, from the other
controls. The R package draws the control at random, 100 or 200 times; with one
test market only as many distinct effects exist as there are controls, so here
each control is used exactly once. That gives the standard error the random
draws converge to, without randomness and with fewer fits.

With several test markets, a placebo effect is the estimate for as many control
markets, drawn at random, treated as if they were the test markets. There are too
many such groups to use them all, so this is the package's own placebo method,
with a fixed seed. It needs more controls than test markets.
"""

import time
import warnings

import numpy as np
import pandas as pd
from diff_diff import SyntheticDiD
from scipy.stats import norm


PLACEBO_DRAWS = 200   # with several test markets, as in the R package synthdid


class _EachControlOnce(SyntheticDiD):
    """SyntheticDiD whose placebo fits use every control as the test market once."""

    def _placebo_variance_se(self, Y_pre_control, *args, **kwargs):
        n = Y_pre_control.shape[1]
        # Last in a row = the control that plays the test market
        rows = [[j for j in range(n) if j != i] + [i] for i in range(n)]
        se, effects = super()._placebo_variance_se(
            Y_pre_control, *args, **{**kwargs, "_placebo_indices": np.array(rows)}
        )
        self.n_placebo = len(effects)
        return se, effects


def run_synthdid(long_df: pd.DataFrame, treated_units: list[str],
                 treatment_start: int, treatment_end: int, config: dict) -> dict:
    """Fit one panel (columns geo, date, Y). Returns the fields that run_tools.py stores."""
    start_time = time.time()
    try:
        df = long_df.loc[long_df["date"] <= treatment_end, ["geo", "date", "Y"]].copy()
        df["geo"] = df["geo"].astype(object)
        df["treated"] = df["geo"].isin(treated_units).astype(int)
        n_treated = len(treated_units)
        n_controls = df["geo"].nunique() - n_treated
        if n_controls < max(3, n_treated + 1):
            raise ValueError("needs at least 3 control markets, and more of them than test markets")
        if n_treated == 1:
            model = _EachControlOnce(n_bootstrap=n_controls)
        else:
            model = SyntheticDiD(variance_method="placebo", n_bootstrap=PLACEBO_DRAWS, seed=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = model.fit(
                df, outcome="Y", treatment="treated", unit="geo", time="date",
                post_periods=list(range(treatment_start, treatment_end + 1)),
            )
        att, se = float(fit.att), float(fit.se)
        if (n_treated == 1 and model.n_placebo != n_controls) or not np.isfinite([att, se]).all() or se <= 0:
            raise ValueError("not every placebo fit succeeded")
        z = norm.ppf(1 - config["alpha"] / 2)
        lo, hi = att - z * se, att + z * se
        test = (df["treated"] == 1) & (df["date"] >= treatment_start)
        base = float(df.loc[test, "Y"].mean()) - att
        return {
            "status": "success",
            "att_level": att, "att_pct": att / base,
            "ci_lower": lo / base, "ci_upper": hi / base,
            "ci_lower_level": lo, "ci_upper_level": hi,
            "significant": bool(lo > 0 or hi < 0),
            "runtime_seconds": time.time() - start_time,
        }
    except Exception as e:
        return {
            "status": "error", "error_message": str(e),
            "att_level": None, "att_pct": None, "ci_lower": None, "ci_upper": None,
            "significant": False, "runtime_seconds": time.time() - start_time,
        }
