"""Weigh the matched circulation difference and follow its incoming energy at KB."""

import itertools
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from ..row_26 import face_balance as fb
from ..row_26 import face_derivative as fd

OUT = Path(__file__).with_suffix(".json")
# strand_chart.json, cases.second.rows. Keep the signed gateway order.
EXTRA_ROWS = (
    (1597174084, 1597174128, 1597174087, 1597174600),
    (1597174128, 1597174104, 1597174131, 1597174084),
    (1597174130, 1597174085, 1597174131, 1597174142),
    (1597174131, 1597174129, 1597174130, 1597174128),
    (1597174600, 1597174084, 1597174603, 1597174648),
)
DARTS = [(4084, 4087), (4084, 4600), (7684, 7816), (7681, 7692)]
HIDDEN = (-4, 1, -4, 3)
RAW = (-8, -2, -5, 0)
EXTRA = (1, 0, 0, 0)
CHI = fd.bs.fr.pw.CHI


def setup(m, extra=(0, 0, 0, 0)):
    p, labels, e, pairs, bk, taps, gx = fd.setup(m)
    g = p.chart
    rows = {a: xyz for a, *xyz in EXTRA_ROWS}
    assert len(g.rows) == 493 and rows.keys().isdisjoint(g.rows)
    g.rows.update(rows)
    for dart, n in zip(DARTS, extra, strict=True):
        bd = g.boundary[g.face(*fd.bs.pw.iw.wave.link(*dart))]
        assert len(bd) == 6
        for d in bd:
            fb.add(e, d, n)
    fd.bs.fr.check_charges(e, labels)
    faces = [g.index[d] for d in (bk[::-1], bk)]
    watch = sorted(set(taps + [gx] + [d for i in faces for d in g.boundary[i]]))
    # Complete the causal neighbourhood of the local fields and every cut current.
    for edge in watch:
        list(g.series(edge, 2))
    assert rows.keys() <= g.visited
    return p, labels, e, pairs, faces, watch, gx


def run(m, extra=(0, 0, 0, 0)):
    p, labels, e, pairs, faces, watch, gx = setup(m, extra)
    g = p.chart
    initial = labels.copy()
    z = [F()] * len(g.area)
    cost, jumps = fd.bs.launch(p, labels, e, z, pairs)
    trace = [(e, z)]
    for _ in range(3):
        e, z = fb.step(g, (e, z))
        trace.append((e, z))
    back, rev = fd.bs.launch(p, labels, e.copy(), z, pairs)
    assert all(rev[d] == -j for d, j in jumps.items())
    assert cost + back == ["0"] * 6 and labels == initial
    return g, trace, faces, watch, gx


def trial(reference, m, extra=(0, 0, 0, 0)):
    g, trace, faces, watch, gx = run(m, extra)
    base = reference[1]
    assert g.boundary == reference[0].boundary
    delta = fb.difference(trace, base)
    initial = delta[0][0]
    support = [d for d, v in initial.items() if d[0] < d[1] and v]
    norm = sum((initial[d] ** 2 for d in support), F())
    raw = sum((trace[0][0][d] ** 2 - base[0][0][d] ** 2 for d in support), F())
    f = faces[0]
    stored = [fb.density(g, f, state) for state in delta]
    incoming = []
    for a, b in itertools.pairwise(delta):
        flows = {d: -fb.outward(d, f, g.index[d[::-1]], a, b) for d in g.boundary[f]}
        assert all(v == 0 for d, v in flows.items() if d != gx)
        incoming.append(flows[gx])
    assert sum(incoming) == stored[-1] and stored[0] == 0
    observations = [([e[d] for d in watch], [z[i] for i in faces]) for e, z in trace]
    return observations, {
        "support": len(support),
        "histogram": dict(
            sorted(Counter(str(abs(initial[d])) for d in support).items())
        ),
        "GX": list(map(str, [e[gx] for e, _ in delta])),
        "norm_over_chi": str(norm),
        "power_difference_over_chi": str(raw),
        "GX_in_over_chi": list(map(str, incoming)),
        "KB_stored_over_chi": list(map(str, stored)),
        "KB_last_b": str(3 * g.area[f] * delta[-1][1][f]),
    }


def report():
    base = run(0)
    obs, plus = trial(base, 1)
    other, extra = trial(base, 1, EXTRA)
    assert other == obs
    blank, zero = trial(base, 0)
    nulls = []
    for turns in (HIDDEN, RAW):
        invisible, reading = trial(base, 0, turns)
        assert invisible == blank
        nulls.append(reading)
    return {
        "chi": str(CHI),
        "manifest": fd.setup(0)[0].faces["runs"]["level202-r3000"],
        "order": [-1, 0, 1],
        "arms": [trial(base, -1)[1], zero, plus],
        "controls": nulls + [extra],
        "comparison_edges": [list(d) for d in base[3]],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
