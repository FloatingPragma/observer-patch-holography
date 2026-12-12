"""Check exchange selectivity, parent readings and the modular domains."""

import json
from math import cos, log, pi, sin

import numpy as np

from . import read as r


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def test_contact_and_purifier():
    v, g, j = r.ports()
    for op in [v, g, j]:
        close(op.conj().T @ op, r.ID)
    for angle in [pi / 7, pi / 4, pi / 3, pi / 2]:
        close(r.exchange(2 * pi - angle), r.exchange(angle).conj().T)
        op = r.echo(angle)
        for x, y in np.ndindex(3, 3):
            same = np.kron(r.ID[x], r.ID[y])
            other = np.kron(r.ID[y], r.ID[x])
            target = (
                same
                if v[x, x] == v[y, y]
                else cos(angle) * same - 1j * sin(angle) * other
            )
            close(op @ same, v[x, x] * target)
    expected = np.zeros((3, 3, 3))
    expected[r.R, r.B, r.A] = expected[r.A, r.B, r.R] = expected[r.B, r.R, r.A] = 1 / 3
    close(abs(r.prepare()) ** 2, expected)


def test_receipt_and_parent():
    data = r.record()
    assert data == json.loads((r.HERE / "record.json").read_bytes())
    parent = json.loads((r.parent.HERE / "record.json").read_bytes())
    a, b = parent["tests"]
    for key, row in [
        ("opening", parent["start"]),
        ("first", a["first"]["end"]),
        ("gentle", b["first"]["end"]),
        ("split", parent["returns"][1]["middle"]),
        ("balanced", parent["returns"][0]["end"]),
        ("stationary_half", a["stationary_half"]["end"]),
    ]:
        trial = data["trials"][key]
        x, y, z = trial["kept"]
        np.testing.assert_allclose(
            [1.5 * (x + y), 1.5 * (x - y), 3 * z],
            [row["u"], row["v"][2], 1],
            atol=3e-10,
            rtol=0,
        )
        gaps = trial["transitions"]
        assert gaps["A"]["gap"] == row["receive"]
        assert gaps["B"]["gap"] == row["emit"]
        assert gaps["H"]["gap"] == r.rnd(-log(row["u"]))
        for item in gaps.values():
            assert item["from_reference"] == r.rnd(16 / 75)


def test_full_and_restricted_modular_gaps():
    # Use operator commutators, without reading any transition ratios.
    rho = r.home(r.visit(r.prepare(), "j", pi / 3)[r.A])
    full = np.diag(-np.log(rho.diagonal().real / rho.trace().real))
    _, g, j = r.ports()
    eig = np.diag([1, 0, 0]) @ j @ np.diag([0, 0, 1])
    assert abs(eig[0, 2]) == 4 / 5
    for frame, weight in [(r.ID, 1 / 4), (g @ g, 1), (g, 5 / 8)]:
        e = frame @ eig @ frame.conj().T
        gap = -log(weight)
        if weight == 5 / 8:
            assert np.linalg.norm(full @ e - e @ full - gap * e) > 0.1
        else:
            close(full @ e - e @ full, gap * e)
        # Only operators in the selected two-dimensional block and its scalar complement.
        p = frame @ np.diag([1, 0, 1]) @ frame.conj().T
        q = r.ID - p
        restricted = p @ rho @ p + q @ rho @ q
        values, basis = np.linalg.eigh(restricted / rho.trace())
        k = basis @ np.diag(-np.log(values)) @ basis.conj().T
        close(k @ e - e @ k, gap * e)


def test_controls_and_unconditioned_readings():
    data = r.record()
    for group in [
        *data["trials"].values(),
        data["omit_filter_pulse"],
        data["reversed_probe"],
    ]:
        raw = np.sum([group["kept"], *group["rejected"]], axis=0)
        np.testing.assert_allclose(raw, 1 / 3, rtol=0, atol=2e-10)
    a = data["trials"]
    assert data["omit_filter_pulse"]["transitions"] == a["opening"]["transitions"]
    assert a["first"]["transitions"] == a["split"]["transitions"]
    assert a["first"]["rejected"] != a["split"]["rejected"]
    assert data["reversed_probe"]["transitions"]["H"]["gap"] == r.rnd(-log(5 / 2))
    assert data["coherence"] == dict(two_drives=0, with_middle_reading=288 / 625)
    for value in data["blocked"].values():
        assert (
            value["gap"] is None
            and value["from_reference"] == value["to_reference"] == 0
        )
    end = a["terminal"]["transitions"]
    assert end["A"]["gap"] is None and end["A"]["from_reference"] > 0
    assert end["H"]["gap"] == r.rnd(log(2))
