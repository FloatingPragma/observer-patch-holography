"""Compare one field-energy rule to a source pilot at six Q-release listeners."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from . import face_balance as fb
from . import q_overlap as run
from . import q_weights as qw

OUT = Path(__file__).with_suffix(".json")
LINKS = {
    "Q": (7412, 7456),
    "BK": (7784, 7787),
    "S": (7766, 7767),
    "R": (7741, 7743),
    "C*": (7413, 7458),
    "D*": (7413, 7415),
}


def pilots(p, h, s, j):
    """Independent DL setting. Two isolated visits on each enabled seam."""
    results = {}
    for key, seams in (
        ("park", ()),
        ("AB", ("AB",)),
        ("CD", ("CD",)),
        ("both", ("AB", "CD")),
    ):
        e = run.launch(h, s, j)
        fb.add(e, (h["D"], h["E"]), 1)
        fb.add(e, (h["D"], h["L"]), -1)
        labels = dict(zip(s.owners, s.words[j], strict=True))
        labels.update({h[t]: 1 for t in "GKYL"})
        labels[run.LINK(7413, 7458)[0]] = 4
        run.bs.fr.check_charges(e, labels)
        for name in seams:
            edge = tuple(h[t] for t in name)
            jump = run.bs.fr.release(p, edge, e, labels)
            assert jump == {"AB": 4, "CD": -4}[name]
        run.bs.fr.check_charges(e, labels)
        results[key] = e
    return results


def watch(g, e):
    first = fb.step(g, (e, [F()] * len(g.area)))
    return first, fb.step(g, first)


def difference_power(g, traces, k, f):
    """Derivative of mean half-difference energy in units of χ/6561."""

    def half(i, j):
        (e, b), (ee, bb) = traces[i][k], traces[j][k]
        de = defaultdict(F, {d: e[d] - ee[d] for d in g.boundary[f]})
        dz = [x - y for x, y in zip(b, bb, strict=True)]
        return 6561 * fb.density(g, f, (de, dz)) / 2

    row = [sum(half(i, j) for j in range(4)) / 2 for i in range(4)]
    # Differentiate both copies at uniform probability 1/4.
    assert row[0] == row[3] and row[1] == row[2]
    return run.slope(row)


def material(g, edge, e, b_stock):
    """Trigger two visits on the sharp -2 answer. All other copies wait."""
    if e[edge] != -2:
        return 0
    b, k = edge
    sector = run.Sector([edge], {b: b_stock, k: 1}, [-2])
    exterior = tuple(
        sum(e[u, v] for v in g.rows[u] if v > 0 and v not in edge)
        for u in sector.owners
    )
    assert sector.exterior == exterior
    assert all(value**2 == 4 for (value,) in sector.fluxes)
    rate = sum(
        abs(v) ** 2
        for v, word in zip(sector.evolve(2), sector.words, strict=True)
        if word[sector.owners.index(k)] == 5
    )
    assert abs(rate - int(b_stock == 5)) < 1e-13
    return int(b_stock == 5)


def backgrounds(p, h, s, order, readers):
    """Check fixed offsets and the distinct conditional material handoff."""
    g = p.chart
    bk = h["B"], h["K"]
    out = {}
    for key in (*qw.LOOPS, "five"):
        es = qw.fields(g, h, s, order, "loop" if key == "five" else key)
        if key == "five":
            face = g.index[run.LINK(*qw.SIDES[2])]
            for e in es:
                for d in g.boundary[face]:
                    fb.add(e, d, -4)
        assert all(e[bk] == -2 for e in es)
        assert [
            material(g, bk, e, s.words[j][s.owners.index(bk[0])])
            for e, j in zip(es, order, strict=True)
        ] == [0, 0, 1, 1]
        trials = [watch(g, e) for e in es]
        offsets = {}
        for name, rec in readers.items():
            d = tuple(rec["link"])
            k = rec["stop"] - 1
            prior = [t[0][0] for t in trials] if k else es
            assert len({e[d] for e in prior}) == 1
            shifts = {
                81 * trace[k][0][d] - v
                for trace, v in zip(trials, rec["electric_times_81"], strict=True)
            }
            assert len(shifts) == 1
            offsets[name] = str(shifts.pop())
        first = [t[0][0] for t in trials]
        assert all(e[bk] == -2 or abs(e[bk] + 2) >= F(1, 9) for e in first)
        hits = [
            material(g, bk, e, s.words[j][s.owners.index(bk[0])])
            for e, j in zip(first, order, strict=True)
        ]
        out[key] = {
            "offset_from_DE_times_81": offsets,
            "integral": [
                w
                for w, e in zip(run.WORDS, first, strict=True)
                if e[bk].denominator == 1
            ],
            "trigger": [
                w for w, e in zip(run.WORDS, first, strict=True) if e[bk] == -2
            ],
            "K_lower": hits,
        }
    return out


def report():
    p, h, s, order = run.setup()
    g = p.chart
    taps = {key: run.LINK(*pair) for key, pair in LINKS.items()}
    seen = {g.face(*d) for edge in taps.values() for d in (edge, edge[::-1])}
    # Both energy ledgers at stop 2 need first and second neighbouring rings.
    for _ in range(2):
        seen.update({g.face(b, a) for f in seen for a, b in g.boundary[f]})
    arms = {name: watch(g, e) for name, e in pilots(p, h, s, order[0]).items()}
    trials = [watch(g, run.launch(h, s, j)) for j in order]
    readers = {}
    for name, d in taps.items():
        k = 0 if name in ("Q", "BK") else 1
        fs = [g.index[d], g.index[d[::-1]]]
        raw = [81 * trace[k][0][d] for trace in trials]
        step = [
            81 * (arms[key][k][0][d] - arms["park"][k][0][d])
            for key in ("AB", "CD", "both")
        ]
        assert step[0] and abs(step[1]) == abs(step[0]) and step[2] == sum(step[:2])
        target = int(-step[1] / step[0])
        if k:
            assert len({trace[0][0][d] for trace in trials}) == 1
        power = [[difference_power(g, trials, t, f) for f in fs] for t in range(k + 1)]
        # Predict from face reports only on the scored copies.
        left, right = fs

        def magnetic_read(trace, k=k, left=left, right=right):
            z = trace[k][1]
            return 81 * (z[left] - z[right])

        assert step == [
            magnetic_read(arms[key]) - magnetic_read(arms["park"])
            for key in ("AB", "CD", "both")
        ]
        magnetic = [magnetic_read(trace) for trace in trials]
        centred = [x - sum(magnetic) / 4 for x in magnetic]
        variance = run.slope([x * x for x in centred])
        assert centred == [x - sum(raw) / 4 for x in raw]
        assert [x - raw[0] for x in raw] == [0, step[1], step[0], step[2]]
        assert variance == target * step[0] ** 2
        assert all(
            v.denominator == 1
            for v in raw + step + [variance] + [entry for row in power for entry in row]
        )
        readers[name] = {
            "link": d,
            "stop": k + 1,
            "area": [g.area[i] for i in fs],
            "target_bits": target,
            "electric_times_81": list(map(int, raw)),
            "pilot_times_81": list(map(int, step)),
            "face_slopes": [list(map(int, row)) for row in power],
            "magnetic_centred_times_81": list(map(int, centred)),
            "link_slope": int(variance),
        }
    # Any independent choices of forward/reverse face order in S,R,D*.
    determinants = []
    for a, b, c in product((1, -1), repeat=3):
        x, y = readers["S"]["face_slopes"][-1][::a]
        u, v = readers["R"]["face_slopes"][-1][::b]
        r, t = readers["D*"]["face_slopes"][-1][::c]
        determinants.append(abs((x + u) * (t - y) - (y + v) * (r - x)))
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "words": run.WORDS,
        "pilot_order": ["AB", "CD", "both"],
        "readers": readers,
        "minimum_abs_determinant": min(determinants),
        "backgrounds": backgrounds(p, h, s, order, readers),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
