"""Restored single-grant calibration and exact charged-lepton ratio bounds."""

from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Particle Data Group, 2026 lepton summary, pp. 1–2, in MeV.
PDG = (
    ("0.51099895069", "0.00000000016"),
    ("105.6583755", "0.0000023"),
    ("1776.93", "0.09"),
)


def readings():
    intervals = [(F(m) - F(s), F(m) + F(s)) for m, s in PDG]
    e, mu, tau = intervals
    ratios = [(lo / e[1], hi / e[0]) for lo, hi in (mu, tau)]
    for lo, hi in ratios:
        assert ceil(lo) > floor(hi)
    assert 207 * e[0] - mu[1] > F("0.1184")
    assert 206 * e[1] < mu[0]
    for (lo, hi), copies, unit, low, high in zip(
        ratios, (2, 6), (206, 3477), (413, 20863), (413, 20865), strict=True
    ):
        assert floor(lo) == floor(hi) == unit
        assert (floor(copies * lo), floor(copies * hi)) == (low, high)
        assert low > copies * unit
        assert floor((copies - 1) * lo) == (copies - 1) * unit
    return intervals


def first_integer_assignment(intervals):
    """Common zero, freely chosen positive scale, one uncertainty per mass."""
    e, mu, tau = intervals
    for n in range(1, 890):
        for k in range(ceil(n * mu[0] / e[1]), floor(n * mu[1] / e[0]) + 1):
            u = max(e[0] / n, mu[0] / k)
            v = min(e[1] / n, mu[1] / k)
            if u > v:
                continue
            first, last = ceil(tau[0] / v), floor(tau[1] / u)
            if first <= last:
                assert max(u, tau[0] / first) <= min(v, tau[1] / first)
                assert (n, k, first, last) == (889, 183817, 3091222, 3091534)
                return n, k, first, last
    raise AssertionError("No common scale in the registered exact search.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    reset = run_path(str(HERE / "reset.py"))
    reset["verify"](reset["load"](HERE / "reset.json.gz"))
    print(
        "First possible electron fund count on a freely refined common scale:",
        first_integer_assignment(readings()),
    )
    print(
        "Lossless pooling, in electron-priced tasks: two muons 413; six taus 20863 to 20865."
    )
