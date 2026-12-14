"""Positive age lottery for the entire six-holder dephased sign sum."""

import json
from pathlib import Path

import numpy as np

from . import first_replies, junction as j, patch_charge
from ..consensus import volume_response

DATA = json.loads(Path(__file__).with_name("junction_pool.json").read_bytes())
HALF = DATA["tickets_by_absolute_offset"]
TICKETS = HALF[:0:-1] + HALF
TOTAL = 2 ** DATA["age_bits"]


def test_operator_bound():
    assert TOTAL == 2**51 and sum(TICKETS) == TOTAL
    assert all(type(w) is int and w > 0 for w in TICKETS)
    assert DATA["age_center"] == 105 and len(TICKETS) == 211
    _, _, gram, actions = j.basis(6, j.EDGES)

    def turn(op, subset=actions):
        # Return the pulled reading times 2 per contact. Odd signs on
        # disjoint simultaneous contacts commute with one another's gates.
        for left, right in reversed(subset):
            real, imag = op[:, right] - op[:, left]
            op = op + op[:, left[right]] + np.stack((-imag, real))
        return op

    # All five pre-visit odd projectors accumulated with denominator 32.
    d = np.zeros((2, 720), dtype=object)
    for k, (left, _) in enumerate(actions):
        seed = np.zeros_like(d)
        seed[0, 0] = 1
        seed[0, left[0]] = -1
        d += turn(seed, actions[:k]) * 2 ** (4 - k)
    # Homogeneous Horner rule. After k+1 terms, denominator 32^(k+1).
    x = np.zeros_like(d)
    for k, w in enumerate(reversed(TICKETS)):
        if k:
            x = turn(x)
        x += d * (w * 32**k)
    shift = turn(x) - 32 * x
    denominator = TOTAL * 32 ** (len(TICKETS) + 1)
    squared = sum((row @ gram.astype(object)) @ row for row in shift)
    assert type(squared) is int and squared > 0
    # The exact gap certificate in test_junction_gap.py supplies 4000.
    assert (4000 * 10**10) ** 2 * squared < (12 * denominator) ** 2


def test_actual_releases():
    assert DATA["order"] == [f"{j.HOLDERS[i]}–{j.HOLDERS[k]}" for i, k in j.EDGES]
    prior = json.loads(j.OUT.read_bytes())["samples"]
    for key, value in DATA["summed_signs"].items():
        sector, _ = j.sector_data(tuple(map(int, key)))
        v = sector.launch()
        rows = []
        for n in range(len(TICKETS)):
            if n in (1, 105, 210):
                assert abs(abs(np.vdot(sector.evolve(3 * n), v)) - 1) < 1e-10
            row = []
            for layer in sector.layers:
                for k in layer:
                    row.append(np.linalg.norm(v - v[sector.swaps[k]]) ** 2 / 4)
                # No earlier read on a continuing copy. Drop the common phase.
                for k in layer:
                    v = (v + 1j * v[sector.swaps[k]]) / (1 + 1j)
            rows.append(row)
        assert np.max(abs(np.array(rows[0]) - prior[key]["first_sweep"])) < 1e-12
        means = (np.array(TICKETS) / TOTAL) @ rows
        assert abs(means.sum() - value / DATA["scale"]) < 5.01e-9
        assert np.max(abs(means.sum() - np.array(prior[key]["estimates"]))) < 1e-6
        wrong = 5 * (means[:2].mean() + means[2:4].mean() + means[4]) / 3
        assert abs(wrong - means.sum()) > 0.005


def test_calibrated_reference():
    s, weights = patch_charge.prepare()
    p0 = patch_charge.SPECTRUM @ weights
    assert 0 < 3 * p0 < 1 and abs(s - patch_charge.slope(p0)) < 1e-12
    common = sum(np.kron(p, p) for p in volume_response.settings()) / 12
    pair = 3 * p0 * np.eye(9) / 9 + (1 - 3 * p0) * common
    basis = first_replies.sign_basis()
    reference = np.array([(1 - p0) / 6] * 6 + [p0 / 3] * 3)
    assert np.max(abs(basis @ pair @ basis.T - np.diag(reference))) < 1e-12
    # Arbitrary individual-channel variation at each of the two stationary controls.
    for test in [np.full(9, 1 / 9), np.array([1] + [0] * 8)]:
        tangent = test - reference
        assert abs(-np.log(reference) @ tangent - s * tangent[-3:].sum()) < 1e-12
