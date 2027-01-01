"""Sharp variable-period ratio for one common flight on all retained links."""

from collections import Counter
from pathlib import Path
from runpy import run_path

FLIGHT = run_path(str(Path(__file__).with_name("flight.py")))
A, B, U, V = (FLIGHT[k] for k in "ABUV")
D, E = (-1, -1), (-2, -1)
NAMES = dict(zip("ABUVDE", (A, B, U, V, D, E)))

# Each tuple gives the mask, multiplicity and a chain of strict comparisons.
# The last integer s adds s*d on the left of each step.
PROOF = (
    (19, 6, "B21 A21", 0), (19, 1, "A3 B5", 0),
    (19, 1, "A4 A5 A6", 0), (19, 5, "A9 B12", 0),
    (22, 6, "B24 A24", 0), (22, 3, "A3 V4 V5", 0),
    (22, 6, "A12 V13", 0), (22, 6, "U1 U2 B3", 0),
    (22, 2, "V1 U1", 0), (22, 4, "V1 U1", 1), (22, 3, "V29 A30", 0),
    (25, 1, "B28 E28", -1), (25, 1, "B29 U28", -1),
    (25, 2, "A3 D3", 0), (25, 1, "A9 B12", 0),
    (25, 1, "E4 U4", 0), (25, 1, "E26 D28", -1),
    (25, 1, "D3 E2", 0), (25, 1, "D4 B4", 0), (25, 1, "D27 A28", -1),
    (25, 2, "U4 U5", 0), (25, 2, "U17 V16", 0),
    (25, 2, "V4 V5", 0), (25, 2, "V17 A18", 0),
    (28, 6, "B27 A27", 0), (28, 6, "A6 B9", 0),
)


def upper_bound(panels):
    """Allow every origin to reset. Only A and B retain gaps across runs."""
    phases, periods, origins = Counter(), Counter(), Counter()
    delay = 0
    for q, weight, chain, s in PROOF:
        assert weight > 0
        events = [(NAMES[z[0]], int(z[1:])) for z in chain.split()]
        for (x, i), (y, j) in zip(events, events[1:]):
            site = FLIGHT["station"]
            assert (site(q, x), i, site(q, y), j, s) in panels[q]
            delay += weight * s
            for z, n, sign in ((x, i, -weight), (y, j, weight)):
                k, r = divmod(n - 1, 12)
                h = (0 if z in (A, B) else q, z)
                phases[h, r] += sign
                origins[q, z] += sign
                periods[h] += sign * k
    assert delay == 0 and not any(phases.values()) and not any(origins.values())
    assert {h: c for h, c in periods.items() if c} == {(0, A): 34, (0, B): -28}


def check():
    masks = FLIGHT["BASE"]["MASKS"]
    panels = {q: FLIGHT["constraints"](None, only=q)[0] for q in masks}
    upper_bound(panels)
    edges = set.union(*panels.values())
    sites = {x for x, _, _, _, _ in edges}
    assert len(sites) == 3 + 4 * 82
    lower, upper = dict.fromkeys(sites, 11), dict.fromkeys(sites, 16)
    lower[0, A], lower[0, B] = 12, 10
    upper[0, A], upper[0, B] = 14, 17
    for q in masks:
        lower[q, (-3, 0)] = 10
        upper[q, (-3, 0)] = 17
        upper[q, (1, 0)] = 15 if q in (19, 22) else 14
    for periods in (lower, upper):
        FLIGHT["witness"](edges, periods, 0)
    FLIGHT["witness"](edges, dict.fromkeys(sites, 12000), 100, margin=1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("One positive flight on all internal links. 5/6 < P_B/P_A < 17/14.")
