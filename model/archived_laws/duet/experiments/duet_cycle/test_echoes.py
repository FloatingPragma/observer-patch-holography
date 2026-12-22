"""Check the blind reader, equality within shells, and every delivered reply."""

import gzip
import json
from math import exp, sqrt

import numpy as np
import pytest

from . import echoes, locate, memory


def test_held_out_predictions():
    digest, (sep, bound), rows = locate.report()
    assert digest == "cdb5a4477b1041db2ad4cecab0648f8621057beae743fc7f088853d8a26504cb"
    assert 0.0476 < sep < 0.0478 and 0 < bound < 1.12e-8
    assert sorted(t[0] for _, t, *_ in rows) == list(range(33))
    for label, truth, _, miss, gain in rows:
        assert label == truth and miss == 0
        assert gain > 64 if truth[0] else gain == 0
    assert sum(r[-1] for r in rows) == pytest.approx(14606.41187, abs=1e-4)


def test_first_change_of_return_and_shell_equivalence():
    stops = tuple(range(1, 11))
    a = exp((sqrt(5) - 3) / 32)
    b = a * exp(-1 / 64)
    blank = locate.forecast(0, 0, 0, 0, stops)
    d = echoes.distances(0)
    paths = np.zeros((20, 20))
    for i, adj in enumerate(memory.layout()[0]):
        paths[i, adj] = 1
    for w in range(1, 33):
        for h, r in d.items():
            observation = locate.forecast(0, h, w, 0, stops)
            if r == 0:
                ratio = sqrt(1 - sqrt(observation[0])) / b
            else:
                j = 2 * r - 1
                np.testing.assert_allclose(
                    observation[:j], blank[:j], rtol=0, atol=1e-13
                )
                count = np.linalg.matrix_power(paths, r)[0, h]
                coeff = 2**j * b * b * a ** (4 * r - 2) * (count / 3**r) ** 2
                sign = 1 if r in (3, 4) else -1
                ratio = sqrt(1 + sign * (sqrt(observation[j]) - sqrt(blank[j])) / coeff)
            assert abs(-64 * np.log(ratio) - w) < 1e-9
    for home, price, delays in [(0, 0, echoes.SURVEY), (13, 1, echoes.CHECK)]:
        reference = locate.models(home, price, delays)
        for idx, (w, r) in enumerate(locate.CLASSES):
            for h in range(20):
                if not w or d[h] == r:
                    q = locate.forecast(home, h, w, price, delays)
                    np.testing.assert_allclose(q, reference[idx], atol=1e-10, rtol=0)


def test_replay_one_complete_source():
    series = json.loads(gzip.decompress(echoes.ARCHIVE.read_bytes()))
    w = np.random.default_rng([20261222, 221]).permutation(33)[0]
    assert echoes.series((0, w)) == series[0]


def test_local_and_joint_books():
    d = echoes.distances(13)
    records = json.loads(gzip.decompress(echoes.ARCHIVE.read_bytes()))
    for books in records:
        (home,) = [i for i, row in enumerate(books) if "deposit" in row]
        assert books[home]["deposit"] % 20 == home
        for observer in (0, 13):
            row = books[observer]
            detectors = bytes.fromhex(row["detectors"])
            assert max(detectors) < 40
            assert bytes.fromhex(row["local"]) == bytes(
                int(hit == observer) for hit in detectors
            )
            if observer == 0:
                assert row["bills"] == ""
                leg_count = d[0]
                payments = row["delivery"]
            else:
                leg_count = sum(d[hit % 20] for hit in detectors)
                payments = row["bills"]
            stream = iter(bytes.fromhex(payments))
            for _ in range(leg_count):
                while (reply := next(stream)) != 3:
                    assert 0 <= reply < 3
                assert next(stream) == 1
            assert next(stream, None) is None
