"""Audit the recorded comparisons and check both spatial bounds independently."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from . import collar, erasure, front, motion


def saved(name):
    return json.loads(
        Path(__file__).with_name(name + ".json").read_text(encoding="utf-8")
    )


def test_no_hidden_launch():
    record = erasure.collect()
    assert record == saved("erasure")
    assert record["differences_mod27"] == 0
    assert record["four"]["early_sha256"] == record["five"]["early_sha256"]
    assert (
        sum(
            a != b
            for a, b in zip(
                record["four"]["residues"], record["five"]["residues"], strict=True
            )
        )
        == 12
    )
    counts = set()
    for trial in record.values():
        if not isinstance(trial, dict) or "truth" not in trial:
            continue
        if "frame_conflicts" in trial["answers"]:
            assert trial["answers"]["frame_conflicts"] > 0
            continue
        for home, q in trial["truth"].items():
            counts.add(q)
            answer = trial["answers"][home]
            assert answer["votes"] == [q] * 6
            assert answer["cases"] == 73
            assert answer["mod9"] == ([3] if q == 3 else [4, 5])
    assert counts == {3, 4, 5}


def test_sparse_record():
    record = collar.collect()
    assert record == saved("collar")
    # Independent prediction from the sizes of the two label classes.
    for k, item in zip((0, 3, 4), record["aperture"], strict=True):
        assert Fraction(item["carried"]) == Fraction(k, 4)
        assert Fraction(item["least_error"]) == Fraction(4 - k, 8)
        assert item["ratios"] == [str(3**k), str(9**k)]
    for station, d in zip((16363, 15527, 12779), (4, 12, 36), strict=True):
        report = record["blind"][str(station)]
        assert report["first"] == d - 2
        # Every two releases in the same class differ in an even number of settings.
        for i, j in combinations(range(8), 2):
            equal = report["groups"][i] == report["groups"][j]
            delta = report["order"][i] ^ report["order"][j]
            assert equal == (delta.bit_count() == 2)
    assert record["raw_errors_in_eight"]["book"][3] == [0, 0, 0]
    assert record["raw_errors_in_eight"]["book"][0] == [4, 1, 0]


def test_local_front():
    record = front.collect()
    assert record == saved("front")
    assert sum(x is None for v in record.values() for x in v["answers"]) == 30
    for bit, edge in enumerate(motion.LINKS):
        for seed, code in enumerate((0, 215, 51), front.SEED):
            run = record[f"{seed}-{code}-{edge[0]}-{edge[1]}"]
            assert run["answers"] == [[bit, d, d] for d in (16, 24, 32)]


def test_mirrors():
    record = motion.collect()
    assert record == saved("motion")
    for seed in (14130171, 14130172):
        for bit in (0, 1):
            v = record["runs"][f"{seed}-hinge-{bit}"]
            assert v["readings"] == [str(bit)] * 3 and v["recoveries"] == 3
            assert v["prediction"] and v["same_maximum"]
    assert min(
        Fraction(v["separation"]) for v in record["stations"].values()
    ) > Fraction(1, 10)


def test_separated_stencil():
    # Compute the two scalar responses on the full two-sublattice chart, with
    # no doubled shifts, powers of B or inferred cancellations in the evolution.
    size = 112
    mid = size // 2
    sign = 1 - 2 * (np.arange(size)[:, None] % 2)

    def transfer(q):
        a, b = q
        return np.stack(
            (
                -(b + np.roll(b, -1, axis=0) + sign * np.roll(b, -1, axis=1)),
                a + np.roll(a, 1, axis=0) + sign * np.roll(a, 1, axis=1),
            )
        )

    prev = np.zeros((2, size, size), dtype=int)
    prev[:, mid, mid] = 1
    cur = transfer(prev)
    for t in range(2, 109):
        prev, cur = cur, (2 * transfer(cur) + 9 * prev) % 27
        if t in (36, 108):
            expected = np.zeros_like(cur)
            step = t // 18
            for (i, j), w in erasure.stencil().items():
                expected[:, mid + step * i, mid + step * j] = w
            assert np.array_equal(cur, expected * pow(2, t - 1, 27) % 27)


def test_independent_receiver_bound():
    # Direct normalized three-lane propagation of a basis, independent of the
    # calibration, translations, detector selection and principal minors.
    b = motion.Bench()
    neighbours = np.array([[b.ix.get(j, 0) for j in b.s.across[i]] for i in b.ids])
    legs = b.s.back[b.ids]
    signs = np.zeros_like(legs, dtype=float)
    for h, (x, _, side, turn, _) in b.chart.items():
        for k, j in enumerate(b.s.across[h]):
            if j in b.ix:
                signs[b.ix[h], k] = (-1) ** (side + x * ((k + turn) % 3 == 2))
    basis = np.zeros((len(b.ids), 3, 10))
    for k, h in enumerate(b.sources):
        basis[b.ix[h], :, k] = 1 / np.sqrt(3)
    receipt = saved("motion")["coverage"]
    for t in range(1, 33):
        sent = signs[:, :, None] * (2 * basis.mean(axis=1, keepdims=True) - basis)
        basis = sent[neighbours, legs]
        basis[signs == 0] = 0
        assert np.allclose((basis * basis).sum(axis=(0, 1)), 1, rtol=0, atol=1e-11)
        if t in motion.TIMES:
            local = basis[b.balls].reshape(len(b.centres), 30, 10)
            eig = np.linalg.eigvalsh(local.transpose(0, 2, 1) @ local)[:, -1]
            lower = receipt[str(t)]["best_floor"] / 10000
            assert lower + 1e-10 < eig.max() < lower + 1e-4 - 1e-10
            assert eig[b.centres.index(receipt[str(t)]["centre"])] >= lower


@pytest.mark.parametrize(
    "diag,strict", [([1, 1], True), ([1, 0], False), ([-1, -1], False)]
)
def test_exact_endpoint(diag, strict):
    assert motion.positive(np.diag(np.array(diag, dtype=object))) == strict
    assert not motion.positive(np.array([[1, 2], [2, 4]], dtype=object))
