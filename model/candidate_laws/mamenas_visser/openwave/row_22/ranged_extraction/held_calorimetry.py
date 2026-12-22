"""Read separate local work stores while the pair's endpoints remain apart."""

from itertools import product

import numpy as np

from ...observer_atlas.smart_batch.records import counts, radius
from ..interacting_link import measure as link


def law(pair, center, source):
    """Return signs and all local donor and store levels."""
    wave = np.einsum("abk,c,d->abcdk", pair, link.I3[0], link.I3[0])
    probabilities = np.zeros((2, 2, 3, 3, 3, 3))
    for i, j in product(range(2), repeat=2):
        sign_a, sign_b = link.SIGNS[i], link.SIGNS[j]
        first = link.booking(wave, (0, 2), sign_a, center[sign_a])
        second = link.booking(first, (1, 3), sign_b, source[sign_b])
        probabilities[i, j] = np.sum(abs(second) ** 2, axis=-1)
    np.testing.assert_allclose(probabilities.sum(), 1)
    return probabilities


def acquire(pair, dial, distance_pulses, seeds):
    center = link.register_in_clock((1, 9), 0, dial)
    source = link.register_in_clock((4, 11), 0, dial)
    for pulse in center.values():
        np.testing.assert_allclose(pulse, link.I3, atol=2e-13)
    copied = pair * np.eye(3)[None, :, :]
    rays = {
        "coherent": pair,
        "copied": copied,
        "blank": np.outer(link.I3[0], link.I3[0])[..., None],
        "upper_at_center": np.outer(link.I3[2], link.I3[0])[..., None],
    }
    laws = {label: law(ray, center, source) for label, ray in rays.items()}
    np.testing.assert_allclose(laws["coherent"], laws["copied"], atol=2e-13)
    energies = np.indices((3, 3, 3, 3)).sum(axis=0)
    store = np.indices((3, 3, 3, 3))[2:].sum(axis=0)
    expected = {
        "coherent": (1, 0.5),
        "copied": (1, 0.5),
        "blank": (0, 0),
        "upper_at_center": (2, 1),
    }
    for label, (initial, captured) in expected.items():
        p = laws[label].sum(axis=(0, 1))
        np.testing.assert_allclose(p[energies != initial], 0, atol=2e-13)
        np.testing.assert_allclose(np.sum(p * store), captured, atol=2e-13)
    results = {}
    for index, (distance, available) in enumerate(distance_pulses.items()):
        arms = {}
        for offset, (label, probabilities) in enumerate(laws.items()):
            stations = []
            for seed in seeds:
                rng = np.random.default_rng([seed, 31, index, offset])
                total = 2**22
                reached = int(rng.binomial(total, available))
                records = counts(rng, probabilities, reached)
                assert int(records.sum()) == reached
                local = records.sum(axis=(0, 1))
                initial, captured = expected[label]
                assert int(np.sum(local * energies)) == reached * initial
                measured = float(np.sum(local * store) / reached)
                err = radius(reached, width=2)
                assert abs(measured - captured) < err
                stations.append(
                    dict(
                        seed=seed,
                        starts=total,
                        denied_placement=total - reached,
                        admitted_signed_counts=records.tolist(),
                        total_matter_rungs=int(np.sum(local * energies)),
                        captured_interval=[measured - err, measured + err],
                    )
                )
            arms[label] = stations
        results[distance] = arms
    return {
        "counts_axis_order": [
            "center_sign",
            "source_sign",
            "center_donor",
            "source_donor",
            "center_store",
            "source_store",
        ],
        "sign_order": ["plus", "minus"],
        "stations_by_range_and_arm": results,
    }
