"""Test loading-cost inference with a finite, charged mixing reservoir."""

from itertools import combinations
from math import comb

import numpy as np
from scipy.sparse.csgraph import connected_components

from ...observer_atlas.smart_batch.records import counts, radius
from ...row_20.comparison_green.instrument import one_contact
from . import native_reference as native


def occupations(ports, labels):
    size = len(ports)
    marks = size // 2
    words = [sum(1 << p for p in subset) for subset in combinations(ports, marks)]
    index = {w: i for i, w in enumerate(words)}
    edges = [edge for edge in labels if set(edge) <= set(ports)]
    transition = np.zeros((len(words), len(words)))
    delivered = np.zeros_like(transition)
    for i, word in enumerate(words):
        for a, b in edges:
            pair = ((word >> a) & 1, (word >> b) & 1)
            bank = one_contact((a, b), *pair, "retained")
            ordinary = one_contact((a, b), *pair, "delivered")
            np.testing.assert_allclose(
                ordinary.sum(axis=1), bank.sum(axis=1), atol=2e-13
            )
            target = 2 * pair[0] + pair[1]
            np.testing.assert_allclose(
                ordinary.sum(axis=0), np.eye(4)[target], atol=2e-13
            )
            delivered[i, i] += ordinary[:, target].sum() / len(edges)
            for output, prob in enumerate(bank.sum(axis=0)):
                if prob:
                    aa, bb = divmod(output, 2)
                    placed = (word & ~(1 << a | 1 << b)) | aa << a | bb << b
                    transition[i, index[placed]] += prob / len(edges)
    np.testing.assert_allclose(transition.sum(axis=1), 1)
    np.testing.assert_allclose(transition, transition.T)
    assert connected_components(transition, directed=False)[0] == 1
    # Read reservoir port 1 and spectator 3, with source 8 held vacant.
    # Port 8 is outside the mixing bank throughout this reference-only arm.
    bins = [2 * ((w >> 3) & 1) + ((w >> 1) & 1) for w in words]
    law = np.bincount(bins, minlength=4) / len(words)
    np.testing.assert_allclose(
        law, [comb(size - 2, marks - k) / comb(size, marks) for k in (0, 1, 1, 2)]
    )
    start = np.eye(len(words))[0]
    held = start @ np.linalg.matrix_power(transition, 1024)
    held_law = np.bincount(bins, weights=held, minlength=4)
    np.testing.assert_allclose(delivered, np.eye(len(words)), atol=2e-13)
    frozen = np.bincount(bins, weights=start @ delivered, minlength=4)
    return held_law, float(np.max(np.abs(held_law - law))), frozen.round(12).tolist()


def odds_interval(bank):
    p = bank / bank.sum()
    err = radius(bank.sum())
    low, high = p - err, p + err
    assert low.min() > 0
    return [
        low[0] * low[3] / (high[1] * high[2]),
        high[0] * high[3] / (low[1] * low[2]),
    ]


def acquire():
    *_, source_hash = native.enroll()
    labels = native.archive.lab.law.LABELLING
    # Connected, nested panels on the enrolled source's cell.
    sites = [1, 5, 9, 3, 4, 2, 11, 0]
    result = {}
    for size in (4, 6, 8):
        law, mixing_error, frozen = occupations(sites[:size], labels)
        assert mixing_error < 1e-10
        result[str(size)] = dict(
            ports=sites[:size],
            delivered_control_00_01_10_11=frozen,
            law=law.round(12).tolist(),
            mixing_error_upper=1e-10,
        )
    # Control probabilities are Gibbs weights with an independently set
    # activity and a known double-load penalty in inverse-temperature units.
    for activity in (0.7, 1.4):
        for penalty in (0, np.log(2)):
            weights = np.array([1, activity, activity, activity**2 * np.exp(-penalty)])
            result[f"bath_{activity}_{penalty:.4f}"] = dict(
                law=(weights / weights.sum()).tolist()
            )
    for i, (label, panel) in enumerate(result.items()):
        banks = []
        for seed in (26401, 26407):
            bank = counts(np.random.default_rng([seed, i]), panel["law"], 2**22)
            band = odds_interval(bank)
            if label.isdigit():
                target = ((int(label) - 2) / int(label)) ** 2
            else:
                target = 1 if label.endswith("0.0000") else 0.5
            assert band[0] <= target <= band[1]
            banks.append(
                dict(seed=seed, counts_00_01_10_11=bank.tolist(), odds_interval=band)
            )
        panel["stations"] = banks
    return dict(
        source_capture_sha256=source_hash,
        retained_offers=1024,
        starts_per_menu=2**22,
        panels=result,
    )
