"""Independent matrix and analytic checks of the two-site comparison."""

from fractions import Fraction as F
from itertools import product
from json import dumps, loads
from math import cos, pi, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_reference.routing import (
    routed as r,
)


def test_receipt_and_controls():
    record = r.run()
    assert loads(dumps(record, default=str)) == loads(
        (r.HERE / "routing.json").read_bytes()
    )
    for result in record["reports"].values():
        for i, t in enumerate(result["rows"]):
            share = result["shifts"][i] / result["shifts"][2]
            expected = int(i != 0)
            for key, angle, offset in (
                ("matched_home", 2 * pi / 3, share - expected),
                ("parity_home", pi, share - expected),
                ("link_home", 2 * pi / 3, share),
                ("initial_only_home", 2 * pi / 3, int(i != 2)),
            ):
                a, b = t[key]
                observed = float(a) + float(b) * sqrt(2 if key == "parity_home" else 3)
                assert abs(observed - (1 + cos(angle * offset)) / 2) < 1e-12


def test_coherent_inputs_and_noncommuting_links():
    # Order × stock × ancillary link. Three unrelated reversible link actions
    # are stricter than a common translation group for testing reversibility.
    random = np.random.default_rng(20261212)
    ancilla = np.eye(3)
    transfer = np.zeros((9, 9), complex)
    for i in range(3):
        h = random.normal(size=(3, 3)) + 1j * random.normal(size=(3, 3))
        transfer[3 * i : 3 * i + 3, 3 * i : 3 * i + 3] = np.linalg.qr(h)[0]
    zero = np.zeros_like(transfer)
    swap = np.block([[zero, transfer.conj().T], [transfer, zero]])
    split = (np.eye(18) + 1j * swap) / np.sqrt(2)

    def local(phases, site):
        v = np.ones((2, 3), complex)
        v[site] = phases
        return np.kron(np.diag(v.ravel()), ancilla)

    r_u = split.conj().T @ local([-1, 1, -1], 1) @ split
    r_l = split.conj().T @ local([1, -1, -1], 1) @ split
    z = np.exp(-1j * pi / 6)
    a = local([z, z, z * z], 0)
    b = local([z, z, z * z], 1)
    original = r_l @ b @ b @ r_l @ r_u @ a @ a @ r_u
    relative = r_l @ b @ r_l @ r_u @ a @ r_u @ a @ a
    for gate, expected in [
        (original, [0, 4, 4, 4, 0, 4]),
        (relative, [2, 4, 6, 2, 0, 2]),
    ]:
        assert (
            np.max(abs(gate - np.kron(np.diag(z ** np.array(expected)), ancilla)))
            < 1e-12
        )
    # Recombining the literal calibrated link needs the translation action.
    # A common phase on both order arms is still present on the full stock.
    outer = split.conj().T @ relative @ split
    assert np.max(abs(outer[:3, :3] - z**2 * ancilla)) < 1e-12
    assert np.max(abs(outer[9:, :3])) < 1e-12


def test_signed_router_classes():
    classes = r.choices()
    assert set(classes["actions"]) == set(product((-1, 1), (-1, 1), (-2, 2)))
    assert [v["pairs"] for v in classes["census"]] == [
        [],
        [],
        [[2, 2, 1]],
        [],
        [[0, 4, 30], [2, 2, 80], [4, 0, 30], [8, 8, 5]],
    ]


def test_discrete_aliases():
    for n in range(-8, 9):
        for i, label in enumerate(("U", "L")):
            f = 3 * n + i
            assert r.home(label, f, r.RELATIVE, 1) == (1, 0)
            assert r.home(label, f, r.PARITY, 1, table=r.OCTAVE) == (int(n % 2 == 0), 0)


def test_no_fictitious_exact_phase():
    # The formulas apply to real shares, but the exact enumeration is
    # deliberately limited to representable roots of unity.
    with pytest.raises(ValueError, match="outside the exact root grid"):
        r.home("U", F(1, 3), r.RELATIVE, 1)
    with pytest.raises(ValueError, match="non-diagonal"):
        r.phases("U", 1, r.ROUTE["U"])
