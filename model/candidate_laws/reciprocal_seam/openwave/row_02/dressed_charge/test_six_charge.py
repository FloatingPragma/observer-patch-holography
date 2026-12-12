"""Reproduce the two-site writes and compare the collective charge meter."""

import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import echo, six_charge as six


def test_six_stock_receipt():
    actual = six.run()
    echo.verify(actual, json.loads(six.RECEIPT.read_bytes()))
    assert [row["field_energy"] for row in actual["panels"]] == ["1/4", "7/12", "2/3"]
    for row in actual["panels"]:
        control = row["readings"]
        np.testing.assert_allclose(
            [control["ordered_odd_survival"], control["ordered_odd_projection_amplitude"],
             control["three_cycles_return"], control["bare_order_minus"],
             control["tilted_order_minus"]], [1/64, -1/8, 1, .75, 1])


@pytest.mark.parametrize("charged,far", [(False, False), (True, False), (True, True)])
def test_colour_loader_and_active_field(charged, far):
    from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import six_charge_field
    aperture = six_charge_field.Aperture()
    paths = list(six.colour_paths(charged, far, 4))
    for order, sign, history in paths:
        permutation = np.eye(3)[np.array(order)-1]
        assert np.linalg.det(permutation) == sign
        assert history == paths[0][2]
    control = six.colour_filter(charged, far)
    assert control["sign_herald"] == control["even_herald"] == "1/6"
    assert control["sign_control_inner_product"] == 0

    def embed(tree):
        x = np.zeros(len(aperture.edges))
        for (i, j), value in tree.items():
            x[aperture.edges.index((min(i, j), max(i, j)))] = value if i < j else -value
        return x

    fields = np.array([embed(f) for f in paths[0][2]])
    c = aperture.c
    # Back-solve the c4 steps, starting from the compact input to the strict birth.
    e, b = fields[-1].copy(), np.zeros(c.shape[1])
    for kick in np.diff(fields, axis=0)[::-1]:
        e -= c @ b / 3
        b += c.T @ e / 3
        e -= kick
    np.testing.assert_allclose(aperture.d @ (e-fields[0]), 0, atol=1e-13)
    for kick in np.diff(fields, axis=0):
        e += kick
        b -= c.T @ e / 3
        e += c @ b / 3
    np.testing.assert_allclose(e, fields[0], atol=1e-13)
    np.testing.assert_allclose(b, 0, atol=1e-13)


@pytest.mark.parametrize("charged,far", [(False, False), (True, False), (True, True)])
def test_each_swap_against_raw_links(charged, far):
    sites = sorted(set(sum(six.EDGES, ())))
    incidence = np.zeros((len(sites), len(six.EDGES)))
    for k, (i, j) in enumerate(six.EDGES):
        incidence[sites.index(i), k] = 1
        incidence[sites.index(j), k] = -1
    expected = []
    for term in repair_terms(0, 6):
        labels = six.word(0, charged, far)
        a, b = six.TIPS[:2]
        r, h = six.INNER[0], six.HUB
        labels[a], labels[r], labels[b] = 0, 6, 1
        charges = [CHARGE_THIRDS[labels[s]] for s in sites]
        e = np.rint(np.linalg.lstsq(incidence, charges, rcond=None)[0]).astype(int)
        np.testing.assert_array_equal(incidence @ e, charges)
        reader = ElectricField(six.EDGES, initial=dict(zip(six.EDGES, map(int, e))))
        hold = b if charged else a
        pairs = [(a, r), (r, a), (a, h), (h, b), (a, h), (r, a), (h, hold)]
        phase = 0
        for n, (x, y) in enumerate(pairs + [(h, hold)]):
            before = reader.read(x, y)
            operation = (repair_terms(0, 6, before)[repair_terms(0, 6).index(term)] if n == 0
                         else swap_term(labels[x], labels[y], before))
            reader.apply_term(x, y, operation)
            labels[x], labels[y] = operation.left, operation.right
            for site in sites:
                assert reader.enclosed([site]) == CHARGE_THIRDS[labels[site]]
            duration = (6 if charged else 14) if n == 6 else 1
            phase += duration * sum(reader.read(i, j)**2 for i, j in six.EDGES)
        assert reader.enclosed(six.INSIDE) == (-3 if charged else 0)
        expected.append(phase)
    assert expected == [six.load(charged, far, (1, 2, 3))["common_phase_numerator"]]*4


def test_unbalanced_meter_and_scalar_marker():
    for swap in (True, False):
        _, phases = six.exchange(True, False, 0, 1, swap, balance=False)
        assert len(set(phases)) > 1
    # A three-valued neutral marker with the same permutations has identical
    # order statistics. A physical spatial rotation requires another reading.
    markers = [np.eye(3)[:, perm] for perm in ((1, 0, 2), (0, 2, 1), (2, 1, 0))]
    assert six.loop_and_orders(markers) == six.loop_and_orders(six.operators(True, False)[0])


def test_internal_doublet_commutes_with_collective_weak_rotations():
    # All eight weak words. Simultaneous raising maps the two multiplicity
    # vectors of the charged branch into the neutral one, up to convention.
    x = np.array([[0, 1], [1, 0]])
    rot = np.eye(2)*np.cos(.37) + 1j*x*np.sin(.37)
    total = np.kron(np.kron(rot, rot), rot)
    energy = np.zeros((8, 8))
    for i, j in ((0, 1), (1, 2), (2, 0)):
        perm = np.arange(8).reshape(2, 2, 2).swapaxes(i, j).ravel()
        energy += (np.eye(8)-np.eye(8)[:, perm])/2
    np.testing.assert_allclose(total @ energy, energy @ total, atol=1e-14)
    np.testing.assert_allclose(np.linalg.eigvalsh(energy), [0]*4+[1.5]*4, atol=1e-14)
