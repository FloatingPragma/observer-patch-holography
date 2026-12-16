"""Recover Q and R variance from free-field records at stops three and four."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from . import q_release as q
from . import q_weights as w

OUT = Path(__file__).with_suffix(".json")
R = (1597177741, 1597177743)
PAIRS = tuple(combinations(range(4), 2))


def difference(a, b):
    e, f = a[0], b[0]
    return defaultdict(F, {d: e[d] - f[d] for d in e.keys() | f.keys()}), [
        x - y for x, y in zip(a[1], b[1], strict=True)
    ]


def history(g, e, count):
    states = [(e, [F()] * len(g.area))]
    for _ in range(count):
        assert all(d in g.index for d, x in states[-1][0].items() if x)
        states.append(q.fb.step(g, states[-1]))
    return states


def pieces(g, state):
    """Electric, magnetic and mixed terms of H*/chi, counting both orientations."""
    e, z = state
    assert all(d in g.index and e[d[::-1]] == -x for d, x in e.items() if x)
    return (
        sum(x * x for x in e.values()) / 2,
        sum(9 * a * x * x for a, x in zip(g.area, z, strict=True)),
        -sum(x * sum(e[d] for d in bd) for bd, x in zip(g.boundary, z, strict=True)),
    )


def read(g, a, b):
    return pieces(g, a), pieces(g, difference(b, a))


def trits(paths, tap):
    raw = [[t[1][0][tap] for t in paths], [t[2][0][R] for t in paths]]
    centres = [sum(values) / 4 for values in raw]
    for row, centre, gain, letters in zip(
        raw, centres, (F(2, 9), F(2, 81)), ((0, 1, -1, 0), (1, 0, 0, -1)), strict=True
    ):
        assert [x - centre for x in row] == [gain * x for x in letters]
    return centres


def report():
    p, h, s, ids = q.apparatus()
    g = p.chart
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    starts = {k: w.fields(g, h, s, ids, k) for k in w.LOOPS}
    paths = [history(g, e, 4) for e in starts["DE"]]
    offsets = {}
    for name, launches in starts.items():
        # A common background drops out before evolution, including outside the chart.
        shifts = [
            {d: e[d] - ref[d] for d in e.keys() | ref.keys() if e[d] != ref[d]}
            for e, ref in zip(launches, starts["DE"], strict=True)
        ]
        assert all(t == shifts[0] for t in shifts)
        offsets[name] = trits([history(g, e, 2) for e in launches], tap)
    pairs = {}
    for i, j in PAIRS:
        trace = [difference(a, b) for a, b in zip(paths[i], paths[j], strict=True)]
        early = tuple(map(sum, read(g, *trace[:2])))
        u, lag = read(g, *trace[3:5])
        assert (sum(u), sum(lag)) == early
        x = (paths[i][1][0][tap] - paths[j][1][0][tap]) * F(9, 2)
        y = (paths[i][2][0][R] - paths[j][2][0][R]) * F(81, 2)
        assert (9 * sum(lag) - sum(u), 2 * sum(u) - 9 * sum(lag)) == (
            8 * x * x,
            8 * y * y,
        )
        pairs[q.NAMES[i] + "-" + q.NAMES[j]] = {
            "early_U_L": early,
            "late_U": u,
            "late_L": lag,
            "dx_dy": (x, y),
        }

    # Correlate an exterior circulation with AD alone on the 174 chi panel.
    varied = [e.copy() for e in starts["held"]]
    face = g.index[1597177748, 1597177751]
    for d in g.boundary[face]:
        assert d not in s.edges and d[::-1] not in s.edges
        q.fb.add(varied[0], d, 1)
    control = [history(g, e, 2) for e in varied]
    assert trits(control, tap) == offsets["held"]
    assert all(sum(pieces(g, t[0])) == 174 for t in control)
    changed = tuple(
        map(sum, read(g, *(difference(control[0][k], control[3][k]) for k in (0, 1))))
    )
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "Q": tap,
        "R": R,
        "offsets_Q1_R2": offsets,
        "terms_in_chi": ["electric", "magnetic", "mixed"],
        "pairs": pairs,
        "changed_AD_BC_U_L": changed,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
