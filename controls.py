"""Reject both false thresholds and a damaged Cholesky factor."""

import contextlib
import io
import runpy

import numpy as np

r = runpy.run_path("ring.py")
run = r["run"]
if not __debug__:
    raise RuntimeError("enable assertions")
for t, s in [(69000, 71600), (72500, 73000)]:
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            run(6, t, s)
    except (ValueError, np.linalg.LinAlgError) as exc:
        print(t, s, "rejected", str(exc))
    else:
        raise AssertionError("false comparison")
original = run.__globals__["cholesky"]


def damage(*args, **kwargs):
    x = original(*args, **kwargs)
    x[0, 0] = 0  # spoil a nonzero pivot
    return x


run.__globals__["cholesky"] = damage
try:
    run(6, 70000, 71600)
except ValueError as exc:
    assert "triplet not certified" in str(exc)
    print("damaged factor rejected")
else:
    raise AssertionError("damaged factor accepted")
