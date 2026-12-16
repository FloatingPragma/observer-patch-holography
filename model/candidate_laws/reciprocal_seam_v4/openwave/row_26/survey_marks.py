"""Compare direct source turns and a reciprocal choice of electric slots."""

from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np

from ... import charts
from . import colour_range as cr, survey_rank as sr

OUT = Path(__file__).with_suffix(".json")
BRANCH = dict(X=3, Y=2, W=4, Z=5)
ANGLES = np.arange(12) * pi / 6


def turn(p):
    a = charts._opposites()[p]
    return np.stack(
        [(charts.pulse(p, t) @ charts.pulse(a, -t))[:3, :3] for t in ANGLES]
    )


def signs(m):
    h = charts.booked_generators()[:, :3, :3]
    analyzer = h - h[list(charts._opposites())]
    values = np.stack(
        [
            (op @ m @ ray @ cr.adj(m)).trace(axis1=-2, axis2=-1).real
            for ray, op in zip(h, analyzer, strict=True)
        ]
    )
    np.testing.assert_allclose(
        values.mean(axis=0), m.trace(axis1=-2, axis2=-1).real / 3, rtol=0, atol=1e-13
    )
    return values.mean(axis=0)


def survey(matched):
    sheet = sr.pv.guide.registration()["1235"]
    moves = {"1": np.broadcast_to(np.eye(3), (12, 3, 3))}
    for site in sr.ALL[1:]:
        parent, child = (
            (BRANCH[site], 0) if site in BRANCH else (int(site) - 1, int(site))
        )
        port = sheet[1][parent, child][-1]
        if matched and port == 10:
            port = charts._opposites()[8]
        moves[site] = turn(port) @ moves[str(parent)]
    out = {}
    for a, b in combinations(sr.ALL, 2):
        y = signs(moves[b] @ cr.adj(moves[a]))
        out[a + b] = float(-1.5 * cr.angles() @ y)
    return out


def report():
    panels = [survey(m) for m in (True, False)]
    changed = {
        k: [round(a, 11), round(panels[1][k], 11)]
        for k, a in panels[0].items()
        if abs(panels[1][k] - a) > 1e-10
    }
    out = {}
    for port in (10, 11):
        y = signs(turn(port) @ turn(8))
        out[str(port)] = dict(
            signs=np.round(y, 12).tolist(),
            return_square=round(float(-1.5 * cr.angles() @ y), 12),
        )
    risk = ((1 + out["10"]["signs"][1]) / 2) ** 140
    assert risk < 0.001
    return dict(
        manifest=json.loads(sr.pv.guide.guide.OUT.read_text())["manifest"],
        direct_vs_inverse=out,
        all_plus_140=risk,
        matched_squares={k: round(a, 11) for k, a in panels[0].items()},
        changed_matched_direct=changed,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
