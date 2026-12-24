"""Finite check of every copied opening and launch. No settlement is inferred here."""

import json
import numpy as np
import pytest
from ..janus_carry.cycle import rotations
from ..janus_carry.reader import reduce_row
from . import patch, trial, overlap


def coefficients(level, openings, stop):
    """One unsigned word encodes 20 coefficients of the unknown launch.

    Run many different openings in parallel. Each output contributes one
    linear functional of the parent launch bits, per opening in the batch.
    """
    near = trial.neighbours(level)
    scale = 4**level
    states = (openings >> np.arange(20, dtype=np.uint32)[:, None]) & 1
    y = [np.uint32(1 << (i // scale)) for i in range(len(near))]
    old = y
    memory = [np.uint32(0)] * len(near)
    timing = [
        [(j, states[i // scale] != states[j // scale]) for j in links]
        for i, links in enumerate(near)
    ]
    yield y
    for _ in range(stop):
        future = old.copy()
        for i, links in enumerate(timing):
            for j, slow in links:
                future[i] = future[i] ^ np.where(
                    slow, memory[i] ^ memory[j], y[i] ^ y[j]
                )
        memory = [a ^ b for a, b in zip(memory, y, strict=True)]
        old, y = y, future
        yield y


def check_batch(openings):
    basis = np.zeros((20, len(openings)), dtype=np.uint32)

    def eliminate(x, insert=False):
        for i in range(20):
            active = (x & np.uint32(1 << i)) != 0
            if insert:
                basis[i] = np.where(active & (basis[i] == 0), x, basis[i])
            x = x ^ np.where(active, basis[i], np.uint32(0))
        return x

    eliminate(np.uint32(1), True)
    targets = [row[0] for row in coefficients(0, openings, 4)]
    outside = [k for i in range(4) for k in trial.neighbours(1)[i] if k >= 4]
    assert len(set(outside)) == 6
    unresolved = []
    for position, row in enumerate(coefficients(1, openings, 9), 1):
        for i in outside:
            eliminate(row[i], True)
        if position in (9, 10):
            # Reduce targets without inserting any of them into the basis.
            missing = np.zeros(len(openings), dtype=bool)
            for x in targets:
                missing |= eliminate(x) != 0
            unresolved.append(openings[missing].tolist())
    return unresolved, np.bincount((basis != 0).sum(axis=0), minlength=21)


def test_rotations_respect_the_blocks():
    coarse, fine = map(trial.neighbours, (0, 1))
    targets = set()
    for image in rotations(fine):
        parents = [image[4 * h] // 4 for h in range(20)]
        assert set(parents) == set(range(20))
        for i, edges in enumerate(fine):
            assert image[i] // 4 == parents[i // 4]
            assert {image[j] for j in edges} == set(fine[image[i]])
        for i, edges in enumerate(coarse):
            assert {parents[j] for j in edges} == set(coarse[parents[i]])
        targets.add(parents[0])
    assert targets == set(range(20))


def test_all_openings():
    # Complementing the opening preserves all contact comparisons.
    counts = np.zeros(21, dtype=np.int64)
    late = []
    for first in range(0, 2**19, 8192):
        seeds = np.arange(first, first + 8192, dtype=np.uint32) * 2
        (nine, ten), tally = check_batch(seeds)
        late.extend(nine)
        assert not ten
        counts += tally
    assert len(late) == 6 and 200484 in late
    assert counts.sum() == 2**19
    assert counts[16:].tolist() == [2, 6, 1752, 121230, 401298]


def test_independent_response_rows():
    for level, stop in [(0, 4), (1, 9)]:
        for u in (0, 1, 200484, 2**20 - 1):
            rows = list(coefficients(level, np.array([u], dtype=np.uint32), stop))
            assembled = patch.design(u, level)
            assert all(
                int(np.asarray(a).item()) == b
                for row, expected in zip(rows, assembled, strict=True)
                for a, b in zip(row, expected, strict=True)
            )


def test_four_bits():
    # The five readings span four dimensions at every home.
    for target in zip(*patch.design(0, 0), strict=True):
        basis = {}
        for x in target:
            k, _ = reduce_row(basis, x, 0)
            if k:
                basis[k.bit_length() - 1] = k, 0
        assert len(basis) == 4


def test_replay():
    data = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    observed = trial.refinement()
    assert observed == data["refinement"]
    for key in ("basis", "ordinary_launch", "collision"):
        assert observed["scores"][key]["miss"] == [0, 0]
    assert observed["scores"]["marked"]["miss"] == [166, 166]
    assert observed["scores"]["marked"]["adjusted"] == 1600
    mixed = trial.matched()
    assert mixed == data["matched"]
    assert mixed["scores"]["correct"] == 1280
    assert mixed["scores"]["rejected"] == 16


def test_ordinary_coefficients():
    near = trial.neighbours(1)
    for u in (0, 9125701430033445):
        rows = overlap.columns(u)
        for j in range(80):
            v = 1 << j
            measured = (v,) + trial.reader.predict(near, u, v, 10)
            for column, word in zip(rows, measured, strict=True):
                assert word == sum(((r >> j) & 1) << i for i, r in enumerate(column))
            for m in overlap.MASKS:
                assert overlap.project(v, m) == (
                    1 << (j // 4) if (m >> (j % 4)) & 1 else 0
                )
                assert (overlap.lift(1 << (j // 4), m) >> j) & 1 == (m >> (j % 4)) & 1


def test_ordinary_overlap():
    saved = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    experiment = trial.ordinary_overlap()
    assert experiment == saved["overlap"]
    assert experiment["differ"] == 1455
    assert experiment["full_rank"] == [0, 365, 478]
    for counts in experiment["identified"].values():
        assert 0 == counts[0] <= counts[1] <= counts[2] == 480


def test_copy_controls():
    books = trial.law.settle(1, 14582000, opening=0, launch=15)
    assert patch.opening(books[3][:12]) == 0
    # Remove just one child, leaving another representative of its block.
    e = books[3][1]
    assert len(e.new) == 3
    with pytest.raises(ValueError, match="Incomplete opening"):
        patch.opening((books[3][0], e._replace(new=e.new[1:]), *books[3][2:]))
    with pytest.raises(ValueError, match="Incomplete patch"):
        patch.recover(0, books[:3])
    mixed = trial.law.settle(1, 14582000, opening=0, launch=1)
    with pytest.raises(ValueError, match="Different local launches"):
        patch.recover(0, mixed[:4])
