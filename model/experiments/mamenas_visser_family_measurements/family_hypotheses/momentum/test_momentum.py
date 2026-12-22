import json
from itertools import product

import numpy as np

from . import __main__ as m


def test_zone_alias_in_every_spatial_direction_for_an_unrelated_coin():
    # Rotated complex coin tests the identity outside the enrolled material bank.
    q, _ = np.linalg.qr(np.arange(1, 17).reshape(4, 4) + 1j * np.diag([1, 2, 4, 8]))
    for origin in [(0, 0, 0), (1, 3, -2)]:
        first, pair = m.propagation(origin, q)
        for mask in m.MASKS:
            indices = m.winding(mask, origin)
            odd, even = m.propagation(indices, q)
            np.testing.assert_allclose(odd, (-1) ** sum(mask) * first, atol=2e-14)
            np.testing.assert_allclose(even, pair, atol=2e-14)
        assert max(m.positions_check(origin, q)) < 3e-13


def test_equal_marginals_and_distinct_joint_histories():
    tables = m.polarimeter()
    locked, independent, dephased = [
        m.joint_probabilities(tables, recipe)
        for recipe in ("locked", "independent", "dephased")
    ]
    np.testing.assert_allclose(locked.sum(axis=1), independent.sum(axis=1), atol=1e-13)
    np.testing.assert_allclose(locked.sum(axis=2), independent.sum(axis=2), atol=1e-13)
    np.testing.assert_allclose(independent, dephased, atol=1e-13)
    assert np.max(abs(locked - independent)) > 0.04


def test_receipt_preserves_denominators_and_blind_decisions():
    data = json.loads((m.HERE / "results.json").read_bytes())
    for lab in data["labs"]:
        for port, probes in product(m.PORTS, [0, 1]):
            record = lab["field"][str(port)][probes]
            assert record["resolved_translations"] == len(m.MASKS)
            assert (
                record["largest_even_tick_amplitude_distance"]
                < 2 * np.sqrt(2) * m.RADIUS
            )
            assert record["odd_tick_parities"] == [sum(mask) % 2 for mask in m.MASKS]
        for lot, row in lab["joint_lots"].items():
            counts = np.asarray(row["counts_by_basis_parity_local_pair"])
            assert counts.shape == (16, 8, 9) and np.all(counts >= 0)
            assert np.all(counts.sum(axis=(1, 2)) == m.JOINT_SHOTS)
            assert row["decision"] == (
                "locked" if data["source_key"][lot] == "locked" else "no resolved lock"
            )
            assert len(row["signs_in_binary_order"]) == 8
            for band in row["signs_in_binary_order"]:
                assert set(band) == {"trace", *m.MODES}
                assert all(h > 0 for _, h in band.values())
