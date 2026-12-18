"""Check both orientations, including their relative phase, against the full right cone."""

import json

import numpy as np
import pytest

from ...seeded_replay import check_draws
from . import audit, pair, ranges, sampling, transfer, witness


@pytest.mark.parametrize("o", (0, 1))
@pytest.mark.parametrize("m", range(1, 10))
def test_channel(o, m):
    k = pair.transit(o, m)
    for colour in (1, 2, 3):
        np.testing.assert_allclose(pair.sector(o, colour, m), np.diag(k), atol=1e-14, rtol=0)
    if m == 9:
        assert 3.74e-6 < min(abs(k)**2) and max(abs(k)**2) < 3.82e-6
    a, b = abs(k)
    assert 4*a*b/(a+b)**2 > .99998
    # Match the complete orientation instrument. This includes the complex
    # off-diagonal entry between the two charges for every pair of inputs.
    prefix = audit.prefix_matrix(o)
    cols = []
    for z, order in zip(k, ((1, 5), (5, 1)), strict=True):
        indices = np.flatnonzero((audit.START[:, -2:] == order).all(axis=1))
        key = audit.START[indices, :-2] @ np.array([1, 6, 36])
        cols.append(z*prefix[indices[np.argsort(key)]])
    expected = np.einsum("aji,bjk->abik", np.conj(cols), cols)
    np.testing.assert_allclose(audit.full(o, pair=True, distance=m), expected,
                               atol=max(abs(k)**2)*1e-11, rtol=0)


def test_sampling():
    actual = sampling.reproduce("pair", pair.report)
    check_draws(json.loads((transfer.HERE / "pair.json").read_bytes()), actual,
                "2d1c54392bdf858d265d85af3262ea02715f3f5c2293e74cb334c2bd7bdbbf1d")


def test_independent_phase_counts():
    runs = json.loads((transfer.HERE / "pair.json").read_bytes())["runs"]
    for o, data in enumerate(runs):
        a, b, d, control = [witness.read(data[k]) for k in pair.ORDER]
        assert d[2].min() > 3700000 and d[2].max() < 7300000
        assert min(abs(d[0])-d[1]) > (.437, .280)[o]
        assert max(abs(control[0])+control[1]) < .0045
        assert np.all(abs(control[0]) <= control[1])
        with pytest.raises(ValueError):
            witness.counts(a, b, control, 64)
        # Expected values for comparison only. The reader receives signed counts.
        for n, reading in ((1, b), (36, d)):
            expected = (16-8*o)*n/108
            resid = abs(np.angle(reading[0]*a[0].conj()*np.exp(-1j*expected)))
            width = np.arcsin(reading[1]/abs(reading[0]))+np.arcsin(a[1]/abs(a[0]))
            assert np.all(resid <= width)
        assert all(list(v) == [36] for v in witness.counts(a, b, d, 64))
        assert all(len(v) >= 17 and 36 in v for v in witness.counts(a, b, d, 1024))
        for record in data.values():
            assert min(record["attempts"]) > record["n"]


def test_earlier_pairs():
    actual = sampling.reproduce("ranges", ranges.report)
    check_draws(json.loads((transfer.HERE / "ranges.json").read_bytes()), actual,
                "dd6782b499d4172c25d3c644cfe76f2168a5b3c77904a06a3358fb8891a9ae79")
    end = json.loads((transfer.HERE / "pair.json").read_bytes())
    for data, last in zip(actual["runs"], end["runs"], strict=True):
        assert ranges.affine_exclusion(data[0], data[4], last["far"]).min() > .3
    missed = 0
    for row in ranges.read():
        m = row["distance"]
        assert row["price"] == (3, 6, 12, 16, 18, 22, 28, 32, 36)[m-1]
        assert row["lower"] > .280
        assert row["stay"] == (m not in (1, 5, 9))
        assert all(list(v) == [row["price"]] for v in row["counts"])
        assert all(row["price"] in v and len(v) >= 15 for v in row["wide"])
        missed += sum(row["price"] not in v for v in row["raw"])
    assert missed >= 220
