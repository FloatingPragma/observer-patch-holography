"""Time two six-contact relays with local waits and compare two returns at 227."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

DIAL = Path(__file__).resolve().parents[1]
LAUNCH = run_path(str(DIAL / "launch.py"))
EDGE, CLOSE, TEST = LAUNCH["EDGE"], LAUNCH["CLOSE"], LAUNCH["TEST"]
add, reduce_row, R = LAUNCH["add"], LAUNCH["reduce_row"], LAUNCH["R"]

RING = (149, 190, 227, 180, 141, 112, 149)
OUT = (
    (149, 9),
    (190, 4),
    (190, 5),
    (227, 6),
    (180, 14),
    (141, 27),
    (112, 24),
    (149, 11),
)
BACK = (
    (149, 11),
    (112, 26),
    (141, 29),
    (180, 16),
    (227, 7),
    (227, 11),
    (190, 10),
    (149, 18),
)
TRIPS = (
    ((227, 5), (190, 5), (227, 6)),
    ((227, 10), (276, 4), (227, 11)),
)
SHIFT = {(58, 87): 1, (87, 58): 1, (149, 190): -1, (190, 149): -1}


def longest(links, ring):
    """Try every starting close in this direction with no intervening wait."""
    forward = dict(pairwise(ring))
    steps = {(u, n): (v, m) for (u, n), (v, m) in links if forward.get(u) == v}
    assert len(steps) == sum(forward.get(u) == v for (u, _), (v, _) in links)
    length = 0
    for start in steps:
        current = start
        for i in range(1, len(ring)):
            if current not in steps:
                break
            current = steps[current]
            length = max(length, i)
    return length


def check(panel, key):
    pred, succ, rc, edges, cold = EDGE["expanded"](panel)
    assert 233 in cold and 276 in cold
    assert not (set(RING) & cold)
    inv = {e: p for p, e in rc.items()}
    assert len(inv) == len(rc)
    links = {(inv[a], inv[b]) for a, b in edges}
    assert all(x in links for trip in TRIPS for x in pairwise(trip))
    assert (longest(links, RING), longest(links, RING[::-1])) == (5, 4)
    basis = {}
    path, root = CLOSE["forest"](edges, basis)

    def gap(u, i, j):
        a, b = rc[u, i], rc[u, j]
        assert a[1] < b[1] and root[a] == root[b]
        return add(path[b], path[a], -1)

    def same(x, y, factor=1):
        return not reduce_row(add(x, y, -factor), basis)

    def relay(trail, ring):
        waits, steps = [], []
        for a, b in pairwise(trail):
            if a[0] == b[0]:
                waits.append((a[0], a[1], b[1]))
            else:
                assert (a, b) in links
                steps.append((a[0], b[0]))
        assert steps == list(pairwise(ring)) and len(waits) == 1
        elapsed = gap(trail[0][0], trail[0][1], trail[-1][1])
        corrected = add(elapsed, gap(*waits[0]), -1)
        assert same(corrected, dict.fromkeys(steps, 1))
        return corrected

    tau = add(
        dict.fromkeys(pairwise(RING), 1), dict.fromkeys(pairwise(RING[::-1]), 1), -1
    )
    assert same(add(relay(OUT, RING), relay(BACK, RING[::-1]), -1), tau)
    first = gap(227, 5, 6)
    second = gap(227, 10, 11)
    early = gap(233, 2, 3)
    assert same(first, R) and same(gap(233, 3, 5), R, 10)
    assert same(gap(149, 9, 11), R, 7) and same(gap(190, 4, 6), R, 11)
    assert sum(early.values()) == 48 and sum(second.values()) == 2
    if key == "B":
        CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))
        assert same(gap(149, 11, 18), R, 26)
        assert same(gap(190, 4, 5), R, 4)
        assert same(gap(227, 7, 10), R, 22)
        assert same(add(second, first, -1), tau)
        assert same(add(early, tau, -1), R, 24)
    else:
        # Perturb both directions equally. The fit checks every price and every order.
        assert SHIFT.keys() <= {(a[0], b[0]) for a, b in edges}
        CLOSE["fit"](pred, succ, edges, path, root, shift=SHIFT)

        def change(form):
            return sum(v * SHIFT.get(p, 0) for p, v in form.items())

        assert [change(x) for x in (R, tau, first, second, early)] == [0, 0, 0, 0, 2]
        assert not same(add(early, tau, -1), R, 24)
    return panel[0][227], panel[0][233]


def main():
    source = TEST["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    panels = list(TEST["R"]["H"]["panels"]())
    assert len(panels) == 8
    words = [check(panels[i], "B" if i % 2 else "A") for i in (2, 3, 6, 7)]
    assert len(set(words)) == 1
    print(
        "Both priorities. Two relays, two returns, reciprocal control and A perturbation."
    )
    for m, a, ratio in [(7, 17, F(9, 7)), (13, 32, F(21, 13))]:
        assert (a + m) % 3 == 0 and m % 3
        assert F(10 * a, m) - 23 == ratio
        assert abs(ratio - 1) >= F(2, m)
        print(
            f"m = {m} on B. Return ratio at 227 is {ratio}. Circulation in rounds {ratio - 1}."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
