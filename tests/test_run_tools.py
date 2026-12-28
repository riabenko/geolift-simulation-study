"""GeoLift intervals without a limit on a side."""
from src.python.run_tools import append_alpha_grid, covers, open_ends, ALPHA_GRID


def test_covers_with_open_ends():
    closed = {"ci_lower_level": -1.0, "ci_upper_level": 2.0}
    assert covers(closed, 0) and not covers(closed, 3) and open_ends(closed) == {}
    upper = {"ci_lower_level": -1.0, "ci_upper_level": None, "ci_open_upper": True}
    assert covers(upper, 1e9) and not covers(upper, -2) and open_ends(upper) == {"ci_open_upper": True}
    both = {"ci_lower_level": None, "ci_upper_level": None, "ci_open_lower": True, "ci_open_upper": True}
    assert covers(both, -1e9)
    assert not covers({"ci_lower_level": None, "ci_upper_level": 2.0}, 0)   # missing, not open


def test_alpha_grid_writes_infinite_bounds(tmp_path):
    n = len(ALPHA_GRID)
    f = tmp_path / "a.csv"
    append_alpha_grid(("A4", "null", 1, "geolift"), {"lower": ["-Inf"] * n, "upper": [1.5] * n, "significant": [0] * n}, f)
    row = f.read_text().splitlines()[1].split(",")
    assert row[4] == "-inf" and row[4 + n] == "1.5" and row[-1] == "0"
