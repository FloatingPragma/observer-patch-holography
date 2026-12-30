"""Test which launch-independent guide-clock offsets can be shared."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

A, B = 1940, 2035
NEG1, NEG2 = "-1/4/1/1603", "-1/4/2/189"
POS1, POS2 = "1/4/3/189", "1/2/3/1603"


def marks(indices, event):
    j = event[1]
    assert j not in indices
    return sum(i < j for i in indices)


def necessary_phases(g, observations):
    _, _, receivers, legs = observations
    path = {a[0] for a, b, interval in legs}
    lower, upper = {}, {}
    pins = g["science"](legs, Q(1, 200), Q(1, 4))
    for u, payer in ((1659, 1642), (A, 1943)):
        assert set(g["RELAY"]["P"]["peers"](u)) - path == {payer}
        cells = [
            (marks(receivers[u], e), interval)
            for e, interval in pins.items()
            if e[0] == u
        ]
        assert len(cells) == 2
        lower[u] = max(lo - Q(n + 1, 2) for n, (lo, hi) in cells)
        upper[u] = min(hi - Q(n, 2) for n, (lo, hi) in cells)
    return lower[1659] - upper[A], upper[1659] - lower[A]


def check(guide):
    g = run_path(str(guide))
    rows = {k: parts for k, *parts in g["archive"]() if k in (NEG1, NEG2, POS1, POS2)}
    assert len(rows) == 4
    # Outer enclosures give necessary phase windows at the trial values.
    p, q = (necessary_phases(g, rows[k]) for k in (POS1, POS2))
    assert p[0] > Q(14246, 100000) > Q(101615, 1000000) > q[1]
    print("The positive guides require disjoint windows for phase(1659) - phase(1940).")
    controls = g["SOURCE"]["load"](guide.parents[2] / "held.json.gz")
    labels = g["SOURCE"]["load"](guide.parents[1] / "labels.json.gz")
    squares = []
    for key in (NEG1, NEG2):
        _, _, recv, legs = rows[key]
        path = [a[0] for a, b, interval in legs] + [legs[-1][1][0]]
        ix = path.index(A)
        assert path[ix + 1] == B
        for u, payer in ((A, 1943), (B, 2038)):
            assert set(g["RELAY"]["P"]["peers"](u)) - set(path) == {payer}
            assert len(recv[u]) == 36
        purchases = controls[key.split("/", 1)[1]]
        square = g["METER"]["squares"](purchases, path)[ix]
        assert g["METER"]["root"](square) == legs[ix][2]
        squares.append(square)
        a_in, a_out, b_in, b_out = (
            legs[ix - 1][1],
            legs[ix][0],
            legs[ix][1],
            legs[ix + 1][0],
        )
        assert a_in[0] == a_out[0] == A and b_in[0] == b_out[0] == B
        words, matched = g["RELAY"]["L"]["signed"](labels[key]["3"], False)
        assert matched[b_in] == a_out
        for u, incoming, outgoing, payer in (
            (A, a_in, a_out, 1943),
            (B, b_in, b_out, 2038),
        ):
            assert recv[u] == [
                i for i, (s, v, _) in enumerate(words[u]) if s == "in" and v == payer
            ]
            assert outgoing[1] == next(
                i
                for i, item in enumerate(words[u])
                if i > incoming[1] and item[0] == "out"
            )
        if key == NEG1:
            assert (marks(recv[A], a_out), marks(recv[B], b_out)) == (3, 4)
            assert a_out[1] < recv[A][3] and recv[B][3] < b_out[1]
        else:
            assert (marks(recv[A], a_in), marks(recv[B], b_in)) == (3, 2)
            assert recv[A][2] < a_in[1] and b_in[1] < recv[B][2]
        print(
            key,
            "A receipt / issue at entries",
            a_in[1] + 1,
            a_out[1] + 1,
            "B receipt / issue",
            b_in[1] + 1,
            b_out[1] + 1,
            "work length squared",
            square,
        )
    assert squares[0] == squares[1]
    print(
        "The first issue-to-issue interval exceeds the fixed phase difference. The second receipt-to-receipt interval is smaller. Equal leg times imply the first wait exceeds the second."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Enable assertions and supply at most the path to guide.py.")
    guide = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) > 1
        else Path(__file__).resolve().with_name("guide.py")
    )
    check(guide)
