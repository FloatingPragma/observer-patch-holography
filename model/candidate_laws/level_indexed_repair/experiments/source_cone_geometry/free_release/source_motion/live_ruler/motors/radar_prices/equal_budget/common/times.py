"""Use the same purchased five-station ruler in all the enrolled clock histories."""

from pathlib import Path
from runpy import run_path
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
OPTICS = run_path(str(HERE.parents[2] / "optical/read.py"))


def verify():
    xx, yy, rx, ry, rz = run_path(str(HERE / "read.py"))["main"]()
    edges, nodes, unstandardized = OPTICS["inputs"]()
    assert (xx, yy) == unstandardized[:2]
    assert (rx, ry, rz) != unstandardized[2:]
    # This certificate now uses edge lengths checked on the actual timing programmes.
    OPTICS["main"]()
    thresholds = run_path(str(OPTICS["LIVE"] / "read.py"))["thresholds"]
    lo_t, hi_t = thresholds((rx, ry, rz))
    assert F(5, 4) < lo_t < hi_t < 2
    print("Equal-inward-speed threshold on the common ruler:", float(lo_t), float(hi_t))
    issue, receive, onward, arrive = nodes
    reach = OPTICS["bracket_motor_marks"](edges)
    assert reach(("mark", 0, 3), issue) and reach(receive, ("mark", 0, 4))
    # Only the two matched outward tickets share one speed here. Reversing an
    # edge can have its own travel time. No original radar return is timed by fiat.
    forward = OPTICS["clock_order_only"](edges)
    for a, b, index in ((issue, receive, 3), (onward, arrive, 4)):
        forward.extend(
            [
                (a, b, OPTICS["term"](index, 1), False),
                (b, a, OPTICS["term"](index, -1), False),
            ]
        )
    lo, hi = F(997, 1000), F(998, 1000)
    assert lo**2 < yy / xx < hi**2
    for q in (lo, hi):
        for t, pz in ((0, F(3, 10)), (1, (1 + q) / 4)):
            limits = OPTICS["limiting_system"](forward, q, t)
            OPTICS["verify_dates"](limits, (F(1, 2), pz, t, q * t))
    print(
        "Exact first transit in X turns: (0, 1) with unconstrained returns, (0, 1/2) with reciprocal echoes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
