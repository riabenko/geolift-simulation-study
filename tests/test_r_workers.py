"""R sessions that stay open for many wrapper calls."""
import os
import shutil
import subprocess

import pytest

from src.python.run_tools import RWorkers

# As the app does: the repository's .Rprofile expects renv, which isn't used here
os.environ.setdefault("R_PROFILE_USER", os.devnull)

pytestmark = pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs R")


@pytest.fixture
def workers():
    w = RWorkers()
    yield w
    w.close()
    assert all(p.poll() is not None for p in w._all)


def script(tmp_path, code):
    f = tmp_path / "job.R"
    f.write_text("args <- commandArgs(trailingOnly = TRUE)\n" + code)
    return ["Rscript", str(f)]


def test_calls_share_a_session_but_not_its_workspace(workers, tmp_path):
    out = tmp_path / "out.txt"
    cmd = script(tmp_path, """
      seen <- exists("left_over") || exists(".Random.seed", globalenv())
      left_over <- runif(1)
      cat(args, seen, Sys.getpid(), "\\n", file = args[1], append = TRUE)""")
    assert workers.run([*cmd, str(out), "a b"], 60) and workers.run([*cmd, str(out), "c"], 60)
    one, two = out.read_text().splitlines()
    assert "a b FALSE" in one and "c FALSE" in two and one.split()[-1] == two.split()[-1]
    assert len(workers._all) == 1


def test_sessions_are_not_shared_between_scripts(workers, tmp_path):
    a = script(tmp_path, "")
    b = ["Rscript", str(tmp_path / "other.R")]
    (tmp_path / "other.R").write_text("")
    assert workers.run(a, 60) and workers.run(b, 60) and workers.run(a, 60) and workers.run([*a, "--lib", "x"], 60)
    assert len(workers._all) == 3


def test_a_failed_call_does_not_stop_the_next_one(workers, tmp_path):
    cmd = script(tmp_path, 'if (args[1] == "error") stop("no"); if (args[1] == "quit") quit(status = 1)')
    assert workers.run([*cmd, "fine"], 60)
    assert not workers.run([*cmd, "error"], 60)
    assert not workers.run([*cmd, "quit"], 60)
    assert workers.run([*cmd, "fine"], 60) and len(workers._all) == 2


def test_a_call_that_takes_too_long_is_stopped(workers, tmp_path):
    cmd = script(tmp_path, "Sys.sleep(as.numeric(args[1]))")
    with pytest.raises(subprocess.TimeoutExpired):
        workers.run([*cmd, "60"], 3)
    assert workers.run([*cmd, "0"], 60)
