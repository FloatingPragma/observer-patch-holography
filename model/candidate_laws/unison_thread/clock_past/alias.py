"""A timing comparison on the actual L3 active writes. No synthetic outcomes."""

from collections import Counter
from itertools import pairwise
from math import asinh, expm1, hypot, log, log1p, pi, sqrt
from pathlib import Path
import json
import sys

from . import history, pack

HERE = Path(__file__).parent
H = 48
WAIT = 0.1
Q = sqrt(8 * pi * sqrt(3) / 1280) / 3


def fibonacci(n, modulus=None):
    """F_n and F_(n+1), exactly, optionally in Z / modulus Z."""
    a, b = 0, 1
    for bit in bin(n)[2:]:
        x, y = a * (2 * b - a), a * a + b * b
        a, b = (x, y) if bit == "0" else (y, x + y)
        if modulus:
            a, b = a % modulus, b % modulus
    return a, b


def phases(h, writes):
    """Check the matrix congruence and both Fibonacci coefficients at each write."""
    if h <= 0 or h % 24:
        raise ValueError("h must be a positive multiple of 24")
    f = fibonacci(h)[0]
    m = 12 * f
    assert f % 12 == 0 and fibonacci(2 * h, f) == (0, 1)
    assert fibonacci(24 * h, m) == (0, 1)
    ref = fibonacci(h, m)
    for j in range(writes):
        assert fibonacci(h * (1 + 24 * j), m) == ref
    phi = (1 + sqrt(5)) / 2
    first = phi ** (-h) / (sqrt(5) * f)
    return dict(
        h=h,
        F_h=f,
        modulus=m,
        step=24 * h,
        n_last=h * (1 + 24 * (writes - 1)),
        first_error=first,
        second_error=phi**2 * first,
        log_z=24 * h * log(phi),
    )


def offsets(height, length):
    """Local eta offsets of dispatch, each contact layer and close."""
    step = (1 - WAIT) * length / (height + 1)
    return [WAIT * length + k * step for k in range(height + 1)] + [length]


def variable(log_s0, length, writes):
    """Dispatch after one proper unit, with no tiny wait rounded to zero.

    Store log(expm1(w_j)) rather than w_j, since expm1(w_j) = 1/s_j.
    The bounds on w_j follow from x/(1+x) <= log(1+x) <= x.
    """
    first = -log_s0
    last = first - (writes - 1) * length
    assert first > 0 > last
    return dict(
        first_log_expm1=first,
        last_log_expm1=last,
        last_log10_wait_bounds=[(last - log(2)) / log(10), last / log(10)],
        proper_wait=1,
    )


def schedule(active, h=H):
    heights = active["heights"]
    writes = len(heights)
    assert writes == active["writes"] == 850 and active["pairs"] == 1920 * writes
    assert max(heights) == active["max_height"] == 17
    assert {str(k): v for k, v in Counter(heights).items()} == active[
        "height_histogram"
    ]
    assert (
        len(active["sign_counts"]) == writes
        and sum(active["sign_counts"]) == active["signs"]
    )
    p = phases(h, writes)
    length = p["log_z"]
    u = length / Q
    wait = WAIT * length
    diameter = 2 * asinh(u)
    assert active["max_writes"] == [
        i + 1 for i, n in enumerate(heights) if n == max(heights)
    ]
    gaps = [b - a for n in heights for a, b in pairwise(offsets(n, length))]
    if min(gaps) <= diameter:
        raise ValueError("insufficient margin for this routing certificate")
    # s0 = (1 + first_error) / expm1(wait). Report its natural log to
    # avoid storing an approximation to 1 + a sub-ulp correction as exact.
    start = log1p(p["first_error"]) - log(expm1(wait))
    unit = pi / 6 * p["second_error"]
    return dict(
        writes=writes,
        pairs=active["pairs"],
        signs=active["signs"],
        histogram=active["height_histogram"],
        tightest_writes=active["max_writes"],
        phases=p,
        q=Q,
        u=u,
        log_s0=start,
        variable_control=variable(start, length, writes),
        log_s_final=start + writes * length,
        static_scale=hypot(1, u) / wait,
        free_fraction=WAIT,
        wait_eta=wait,
        diameter_eta=diameter,
        layer_gaps=len(gaps),
        offsets_at_17=offsets(17, length),
        min_gap_eta=min(gaps),
        slack_eta=min(gaps) - diameter,
        ideal_operator_error=unit,
        ideal_joint_TV=writes * 1280 * unit,
    )


def report(root=None):
    src = HERE / "history.json"
    data = json.loads(src.read_bytes())
    meta = json.loads((HERE / "source.json").read_bytes())
    if root is not None:
        if history.report(root) != data:
            raise ValueError("history does not match both deliveries")
    assert data["source"]["manifest"] == meta["manifest"]
    assert data["source"]["files"] == meta["history"]
    assert data["source"]["receivers"] == meta["receivers"]
    # An explicit extra causal relation for this timing assignment.
    other = data["order"]["witness"]
    assert other["event"] == [1206, 32] and other["previous_steps"][0] > 4
    for key in ("union", "early_import"):
        assert other[key][0] < 28 < other[key][1]
    return dict(
        history=pack.digest(src),
        manifest=meta["manifest"],
        extra=[[397, 28], [1206, 32]],
        **schedule(data["active"]),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else None),
            indent=1,
            allow_nan=False,
        )
    )
