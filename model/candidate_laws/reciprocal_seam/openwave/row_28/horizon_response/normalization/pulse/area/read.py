"""One stored answer for twelve port questions, with an angular-area control."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import acos, pi, sin, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from .. import read as pulse
from .....record_ball.recovery.ports import read as ports
from .....record_ball.recovery.ports.cover import read as cover
from .....record_ball.recovery.screen import read as screen

HERE = Path(__file__).resolve().parent
FACES = ports.FACES
P = tuple(range(12))
SIDE = ports.EDGES
D = sqrt(3 + 6 / sqrt(5))
# Read the home sign along j on trials that accept port i.
EXTRA = ((0, 1), (0, 4), (1, 0), (1, 4), (2, 0), (2, 4), (3, 1), (3, 4))


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def gram(i, j):
    # a+b/sqrt(5), determined solely by the calibrated port graph.
    def linked(x, y):
        return tuple(sorted((x, y))) in SIDE

    if i == j:
        return 1, 0
    if linked(i, j):
        return 0, 1
    if any(linked(i, k) and linked(k, j) for k in P):
        return 0, -1
    return -1, 0


def enumerate_masks():
    # For any subset, enclose the length of the vector sum minus half its size.
    lo, hi = Q(44721359, 10**8), Q(44721360, 10**8)
    assert 5 * lo**2 < 1 < 5 * hi**2
    assert 3 + 6 * lo > Q(23839, 10000) ** 2
    wins = []
    totals = []
    for k in range(13):
        total = 0
        for subset in combinations(P, k):
            g = [gram(i, j) for i in subset for j in subset]
            a, b = sum(x for x, _ in g), sum(y for _, y in g)
            if k == 3 and (a, b) == (3, 6):
                wins.append(subset)
            else:
                assert a + max(b * lo, b * hi) < (Q(k, 2) + Q(753, 1000)) ** 2
            total += 1
        totals.append(total)
    assert wins == FACES and sum(totals) == 4096
    return totals


def certificate():
    # A nonzero reduction proves a nonzero determinant over Q(sqrt 5).
    # 1/sqrt(5) -> 3 mod 11 since 5*3^2 = 1 mod 11.
    m = [[int(i in f) for f in FACES] for i in P]
    assert sp.Matrix(m).rank() == 12
    for i, j in EXTRA:
        m.append(
            [
                sum(a + 3 * b for a, b in (gram(k, j) for k in f)) if i in f else 0
                for f in FACES
            ]
        )
    det = int(sp.Matrix(m).det(method="domain-ge") % 11)
    assert det != 0
    return det


def common(axes, centres):
    # One uniform choice among ten opposite axes before the eventual question.
    tables = {}
    for i, f in enumerate(FACES):
        if i in tables:
            continue
        (j,) = np.flatnonzero(np.linalg.norm(centres + centres[i], axis=1) < 1e-10)
        assert set(f).isdisjoint(FACES[j])
        obs = sum(x * y for x, y in zip(centres[i], pulse.ball.PAULI, strict=True))
        _, basis = np.linalg.eigh(obs)
        rec = ports.parent
        change = sqrt(2) * rec.START.conj().T @ basis[:, ::-1]
        yes, no = rec.visit(rec.START, pi, change)
        tables[i] = pulse.ball.marginal(yes) / 10
        tables[int(j)] = pulse.ball.marginal(no) / 10
    assert len(tables) == 20
    np.testing.assert_allclose(sum(tables.values()), np.eye(2) / 2, rtol=0, atol=1e-12)
    for j, t in tables.items():
        assert abs(t.trace() - 1 / 20) < 1e-12
        np.testing.assert_allclose(
            20 * ports.parent.signs(t), centres[j], atol=1e-12, rtol=0
        )
    coverage = []
    for i in P:
        t = sum(tables[j] for j, f in enumerate(FACES) if i in f)
        assert abs(t.trace() - 1 / 4) < 1e-12
        v = ports.parent.signs(t)
        np.testing.assert_allclose(4 * v, axes[i] * D / 3, atol=1e-12, rtol=0)
        coverage.append(v)
    return [float(f"{axes[j] @ coverage[i]:.12g}") for i, j in EXTRA]


def pulse_checks():
    prior = json.loads((pulse.HERE / "record.json").read_bytes())
    out = []
    for row in prior["stations"]:
        h = row["h"]
        assert 0 < float(Q(prior["absolute_phase_error"])) < h and h < pi
        all_rows = pulse.archive(h)
        lost = sum(table for flags, table in all_rows.items() if "1" in flags)
        f = sin(h / 2) ** 2 / 2
        assert abs(lost.trace() / f - 1) < 1e-10
        np.testing.assert_allclose(
            ports.parent.signs(lost) / f, [-1, 0, 0], atol=1e-10, rtol=0
        )
        assert abs(f - row["x"] / (1 + row["x"])) < 1e-16
        out.append(
            dict(
                owner=row["owner"],
                fraction=float(f"{f:.12g}"),
                max_mean=round(1 - f, 14),
                signed_sum_excess=float(f"{f * f:.12g}"),
            )
        )
    return prior, out


def result():
    parent, loss = pulse_checks()
    source = json.loads((ports.HERE / "record.json").read_bytes())
    evidence = json.loads((cover.HERE / "record.json").read_bytes())
    assert parent["ports"] == source["ports"] and parent["sites"] == source["sites"]
    assert parent["manifests"] == source["manifests"]
    assert evidence["manifest_sha256"] == parent["manifests"]["level202-r7904"]
    assert source["faces"] == evidence["faces"] == list(map(list, FACES))
    assert (
        evidence["pooled"]["folds"] == [] and len(evidence["pooled"]["containing"]) == 1
    )
    a, rows = zip(*(ports.trial(i) for i in P))
    assert list(rows) == source["colour"]
    assert [row["weights"][1] for row in rows] == [0.25] * 12
    axes = np.array(a)
    expected = np.array(
        [
            [
                sum(t * u for t, u in zip(gram(i, j), [1, 1 / sqrt(5)], strict=True))
                for i in P
            ]
            for j in P
        ]
    )
    np.testing.assert_allclose(axes @ axes.T, expected, atol=1e-11, rtol=0)
    centres = np.array([axes[list(f)].sum(0) / D for f in FACES])
    extra = common(axes, centres)
    c = 1 / sqrt(5)
    mean = 3 * acos(c) / (2 * pi / 5) * sqrt((1 - c) / (3 * (1 + c)))
    assert mean < 19 / 20 and mean * D / 3 < 0.75 < D / 3
    assert screen.LEVEL == 202 and screen.COUNT == 20 * 4**202
    return dict(
        release=parent["release"],
        manifests=parent["manifests"],
        sites=parent["sites"],
        pulse_sha256=digest(pulse.HERE / "record.json"),
        port_sha256=digest(ports.HERE / "record.json"),
        cover_sha256=digest(cover.HERE / "record.json"),
        first_flag=loss,
        masks_by_size=enumerate_masks(),
        faces=list(map(list, FACES)),
        extra=list(map(list, EXTRA)),
        det_mod_11=certificate(),
        cross_projections_per_trial=extra,
        optimal_mean=round(D / 3, 12),
        face_count=20,
        primitive_cells_per_root=str(screen.COUNT // 20),
        angular_face_mean=round(mean, 12),
        angular_odd=round((1 - mean**2) / 4, 12),
        angular_star_mean=round(mean * D / 3, 12),
    )


if __name__ == "__main__":
    print(json.dumps(result(), indent=2))
