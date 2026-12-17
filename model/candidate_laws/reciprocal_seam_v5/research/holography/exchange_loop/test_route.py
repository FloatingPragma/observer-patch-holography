"""Check the rank of the actual route and the ambiguity of its side detector."""

from itertools import product

import numpy as np

from . import source

archive = source.archive
HOMES = source.FORK
ORIGINS = [790, 796, 785, 787]


def distances(rows, receiver):
    """First counts up to four contacts, using enrollment alone."""
    def ball(h):
        d = {h: 0}
        for j in (1, 2):
            for x in list(d):
                for k, t in archive.links(rows[x]).items():
                    if t:
                        d.setdefault(k, j)
        return d

    base = ball(receiver)
    targets = [ball(i) for i in ORIGINS]
    return [min(base[x] + local[x] for x in base.keys() & local.keys()) for local in targets]


def reconstruct(anchors, reports):
    choices = []
    for h in range(4):
        r = reports[0][h]
        points = np.array(list(product(range(-r, r + 1), repeat=4)))
        for k, column in reports.items():
            delta = (points - anchors[k]) * (1 if k < 4 else -1)
            valid = (delta.max(axis=1) == column[h]) & (abs(delta).max(axis=1) == column[h])
            points = points[valid]
        choices.append(points)
    for p, q, r, side in product(*choices):
        if max(abs(p - q)) == max(abs(q - r)) == max(abs(r - side)) == 1:
            yield np.array([p, q, r, side])


def test_survey():
    rows = source.field_extra.registration()
    names = list(map(int, archive.stream.PANEL))
    _, ranges, _ = archive.stream.inputs()
    anchors = np.array(archive.ldc({1114: rows[1114]})["anchors"])
    for a, b in [(790, 796), (796, 785), (785, 787)]:
        assert archive.links(rows[a])[b] == archive.links(rows[b])[a] > 0

    def observed(k):
        result = []
        for h in ORIGINS:
            rec, = np.frombuffer(bytes.fromhex(rows[h][7]), archive.stream.ROW)
            result.append(archive.assess.record(rec)["versions"][k])
        return result

    for j in range(7):
        reports = {k: observed(k) for k in range(7) if k != j}
        if j < 4:
            reports[j] = distances(rows, names[j] - archive.BASE)
            assert reports[j] == observed(j)
        for axis in (2, 4):
            basis = anchors[:, [0, 1, axis, 3]]
            assert np.array_equal(abs(basis[:, None] - basis).max(axis=2), ranges)
            options = list(reconstruct(basis, reports))
            assert len(options) == 3
            assert {tuple(o[-1]) for o in options} == {(-1, v, 3, 3) for v in (-1, 0, 1)}
            for o in options:
                assert np.array_equal(abs(o - basis[j]).max(axis=1), observed(j))
                route = np.vstack([o[:3], basis[1]]) - basis[0]
                assert round(np.linalg.det(route)) == -8


def test_published_displays():
    panel = archive.ldc(source.field_extra.registration())
    assert len(panel["views"]) == 28
    for i, view in enumerate(panel["views"]):
        p = np.array([view[archive.BASE + h] for h in HOMES])
        assert np.linalg.matrix_rank(p[:5] - p[4]) == 3
        assert np.linalg.matrix_rank(p[[1, 2, 3]] - p[5]) == 2
        assert round(np.linalg.det(p[:3] - p[5])) == (-8 if i // 7 % 2 == 0 else -12)
