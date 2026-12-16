"""Test one fixed face weighting against all tangents to the four Q words."""

import json
from fractions import Fraction as F
from pathlib import Path

from . import q_profile as q

OUT = Path(__file__).with_suffix(".json")
# Oriented faces named by one boundary link. Short addresses as in q_profile.
SIDES = (
    (7736, 7784),
    (7764, 7767),
    (7737, 7739),
    (7412, 7456),
    (7732, 7735),
    (7781, 7783),
    (7432, 7435),
    (7765, 7773),
    (7765, 7767),
    (7733, 7735),
    (7409, 7420),
    (7408, 7411),
    (7412, 7415),
    (7413, 7415),
    (7432, 7456),
)
# The last five screens all start with the same total energy.
LOOPS = {
    "DE": (),
    "DL": (),
    "loop": ((2, -1),),
    "held": ((4, 1), (5, 3), (6, -1), (10, 3), (13, 2)),
    "I": ((2, 1),),
    "II": ((5, 1),),
    "III": ((2, -1), (6, -1)),
    "IV": ((2, -1), (9, -1)),
    "V": ((2, -1), (10, -1)),
}
WEIGHTS = (0, 12, 4, 8, 65, 65, 19, 26, 26, 0, 9, 0, 9, 9, 9)


def fields(g, h, s, order, name):
    result = []
    for j in order:
        e = q.run.launch(h, s, j)
        active = [e[d] for d in s.edges]
        spare = "E"
        if name == "DL":
            q.fb.add(e, (h["D"], h["E"]), 1)
            q.fb.add(e, (h["D"], h["L"]), -1)
            spare = "L"
        for pos, turn in LOOPS[name]:
            f = g.face(*q.run.LINK(*SIDES[pos]))
            for edge in g.boundary[f]:
                q.fb.add(e, edge, turn)
        assert active == [e[d] for d in s.edges]
        labels = dict(zip(s.owners, s.words[j], strict=True))
        labels.update({h[a]: 1 for a in "GKY" + spare})
        labels[q.BASE + 7413] = 4
        q.run.bs.fr.check_charges(e, labels)
        # Only incident faces acquire curl. Include both faces of each changed edge.
        source = {g.face(*d) for d, v in e.items() if v}
        for i in sorted(source):
            for a, b in g.boundary[i]:
                g.face(b, a)
        result.append(e)
    return result


def report():
    p, h, s, order = q.run.setup()
    g = p.chart
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    starts = {name: fields(g, h, s, order, name) for name in LOOPS}
    ids = [g.index[q.run.LINK(*d)] for d in SIDES]
    assert len(set(ids)) == len(ids)
    settings = {}
    for name, launch in starts.items():
        states = [q.fb.step(g, (e, [F()] * len(g.area))) for e in launch]
        rows = [
            [q.fb.density(g, i, state) for state in states] for i in range(len(g.area))
        ]
        energy = sum(rows[i][0] for i in range(len(rows)))
        assert energy.denominator == 1
        for j, e in enumerate(launch):
            assert (
                sum(row[j] for row in rows)
                == sum(v * v for v in e.values()) / 2
                == energy
            )
        assert all(i in ids or len(set(row)) == 1 for i, row in enumerate(rows))
        contrasts = []
        for i in ids:
            a, b, c, d = rows[i]
            contrasts.append(q.packed(81, (a - d, b - c, q.run.slope(rows[i]))))
        score = [
            sum(F(w, 144) * x for w, x in zip(WEIGHTS, t, strict=True))
            for t in zip(*contrasts, strict=True)
        ]
        settings[name] = {
            "loops": LOOPS[name],
            "total_in_chi": int(energy),
            "Q1_times_18": q.packed(18, [e[tap] for e, z in states]),
            "contrasts": contrasts,
            "weighted": list(map(str, score)),
        }
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "words": q.run.WORDS,
        "address_prefix": q.BASE,
        "sides": [q.dart(q.run.LINK(*d)) for d in SIDES],
        "columns": ["AD-BC", "AC-BD", "(AC+BD-AD-BC)/2"],
        "weights_times_144": WEIGHTS,
        "settings": settings,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
