"""Audit the two-packet comparison without a signed action on colour triples."""

from itertools import combinations, permutations
from math import sqrt

import numpy as np

from . import weak_interchange as h


def test_aperture_and_bounds():
    row = h.run()
    assert row["source"]["manifest_sha256"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac")
    assert row["stage"] == [[645, 653, -1], [665, 667, 3], [665, 998, -3],
                            [694, 700, 1], [996, 999, -1], [998, 999, -3]]
    assert row["split_failure_lower"] == "3/80" and row["within_bins"] == 2304
    assert 4.9757835 < row["line"] < 4.975784
    assert .01010884 < row["one"] < .01010886 and .00010218 < row["two"] < .00010220
    assert row["matched"] == dict(zero=1, plus=1, minus=1, distinct=.5, odd=0, private=.75)
    assert row["turned"] == dict(zero=.5, plus=0, minus=1, distinct=.5, odd=.5, private=.5)
    assert row["changed"] == {k: 1-v for k, v in row["matched"].items()}


def test_labelled_line_and_turn():
    labels = np.array(list(permutations(range(12), 5)))
    rgb, lower, double = labels[:, :3], labels[:, 3], labels[:, 4]
    i, j, k = rgb.T
    sign = np.sign((i-j)*(j-k)*(k-i))
    key = np.column_stack((np.sort(rgb, axis=1), lower))
    rank = h.c.INDEX[key @ h.c.KEY]
    line = sign[:, None]*h.c.line_basis(1)[rank]/sqrt(48)
    b = sign[:, None]*h.packet()[1][rank]/sqrt(48)
    assert len(labels) == 95040 and rank.min() == 0
    np.testing.assert_allclose(b.T @ b, np.eye(2), atol=1e-12)
    address = 12**np.arange(5)
    lookup = np.full(12**5, -1)
    lookup[labels @ address] = np.arange(len(labels))
    for p, op in ((h.TURN, -h.rail.X), (h.INVERT, np.eye(2)), (h.HALF, np.eye(2))):
        dest = lookup[p[labels] @ address]
        assert dest.min() >= 0
        np.testing.assert_allclose(b[dest], b @ op, atol=1e-12, rtol=0)
    # A particular failing D placement suffices for the split-routing bound.
    # Choose the first of each pair as the D destination at risk.
    for i, j in combinations(range(12), 2):
        bad = line[(double == i) & (lower != j) & (rgb != j).all(axis=1)]
        assert np.linalg.eigvalsh(bad.T @ bad)[0] > 3/80


def test_physical_slots_and_flux():
    # Follow forty-eight distinct marks through the twelve mouths per hop.
    # At every hop check the write for every raw placement of the five labels.
    slots = np.array(list(permutations(range(12), 5)))
    words = np.zeros((len(slots), 12), dtype=np.int8)
    words[np.arange(len(words))[:, None], slots] = [1, 2, 3, 5, 6]
    for direction in (False, True):
        table = [h.swap_term(x, 0) if direction else h.swap_term(0, x) for x in range(7)]
        assert all(t.amplitude == 1 and t.collar is None for t in table)
        np.testing.assert_array_equal(np.array([t.flux for t in table])[words].sum(axis=1),
                                      3 if direction else -3)
    a, b, x, y = h.A, h.B, h.H, h.J

    def stock(key):
        return ([1, 2, 3, 5, 6]+[0]*7)[key % 12] if key//12 in (a, b) else 0

    group = h.c.angular.actions()[0]
    charts = {a: h.IDENTITY, b: h.TURN, x: group[3], y: group[5]}
    records = []
    for order, expected in ((h.RETURN, (a, b, x, y)), (h.CROSS, (b, a, y, x))):
        marks = {i: 12*i+np.argsort(charts[i]) for i in charts}
        flux = dict.fromkeys(h.site.PEERS, 0)
        record = []
        for j in order:
            for u, v in zip(charts[a], charts[j], strict=True):
                left, right = marks[a][u], marks[j][v]
                # One particular complete word checks the field history.
                flux[j] = h.swap_term(stock(left), stock(right), flux[j]).flux
                marks[a][u], marks[j][v] = right, left
            record.append(tuple(flux.values()))
        assert not any(record[-1])
        for loc, src in zip(charts, expected, strict=True):
            np.testing.assert_array_equal(marks[loc][charts[loc]], 12*src+h.IDENTITY)
        records.append(record)
    assert records[0][:3] == records[1][:3] and records[0][3] != records[1][3]


def test_statistics_with_unread_references_and_reordering():
    # Two independent private Bell pairs in reference-pair then output-pair order.
    bell = np.eye(4).ravel()/2
    for changed, expected in ((False, .75), (True, .25)):
        sent = np.kron(np.eye(4), h.relative(exterior=changed)) @ bell
        assert (bell+sent) @ (bell+sent)/4 == expected
        # A persistent copy of the fourth field record kills all interference.
        marked = (np.kron([1, 0], bell)+np.kron([0, 1], sent))/2
        np.testing.assert_allclose(marked @ marked, .5)
    # Compute the exterior sign by reordering the two endpoints after each hop.
    for ranking in permutations((h.A, h.B, h.H, h.J)):
        for path, target in ((h.CROSS, -1), (h.RETURN, 1)):
            pair = sorted((h.A, h.B), key=ranking.index)
            phase = 1
            for j in path:
                pair = [{h.A: j, j: h.A}.get(i, i) for i in pair]
                if ranking.index(pair[0]) > ranking.index(pair[1]):
                    pair.reverse()
                    phase *= -1
            assert phase == target
