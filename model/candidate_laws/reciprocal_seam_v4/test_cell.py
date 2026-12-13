"""Check the settled-contact readouts without importing any stored result."""

from itertools import combinations
from math import pi

import numpy as np

from . import cell
from .dynamics import Sector


def test_reference_and_transfer():
    # The held row balances every arm, including after transfer.
    q = np.array([1, 1, 1, 0, -3])
    prices = np.array([23, 23, 23, 14, 14])
    for i in range(1, 6):
        tail, f = cell.reference(i)
        assert sorted((i, *tail)) == [1, 2, 3, 4, 5]
        assert f[0] == q[i - 1] and np.dot(f, f) == prices[i - 1]
        np.testing.assert_array_equal(np.diff([*f, 0]), q[np.array(tail) - 1])
    g = pi / 4
    r = q**2 / 216
    w = np.hypot(g, r)
    for n in (0, 1, 2, 4, 27):
        phase = np.exp(-1j * n * (g + r + prices / 108))
        u = np.sin(w * n) / w
        expected = phase * np.array([np.cos(w * n) + 1j * r * u, 1j * g * u])
        np.testing.assert_allclose(cell.route(n), expected, atol=2e-13, rtol=0)
        np.testing.assert_allclose(cell.route(n, (11, 5)), expected, atol=2e-13, rtol=0)
    assert np.all((g / w)[q != 0] < 1)


def test_balanced_spectators():
    # The reference's four links are parked by the apparatus. Recompute
    # diagonal entries and active permutations from the balanced tree.
    for i in range(1, 6):
        tail, f = cell.reference(i)
        path = (1, 0, 5, 4, 2, 3)
        edges = ((0, 1), (0, 5), (5, 4), (4, 2), (2, 3))
        assert all(tuple(sorted(e)) in cell.CELL_SEAMS for e in edges)
        s = Sector(edges, dict(zip(path, (0, i, *tail), strict=True)), (0, *f))
        assert not any(s.exterior)
        moved = s.swaps[0, 0]
        assert s.swaps[0, moved] == 0
        assert s.fluxes[moved] == (-f[0], *f)
        assert s.electric[0] == sum(x * x for x in f) / 108
        assert s.electric[moved] == (sum(x * x for x in f) + f[0] ** 2) / 108


def test_receiver_and_which_charge():
    n = 2
    row = cell.read(n)
    assert row["isolated_orientations"] == 60
    prices = []
    for i in range(1, 6):
        s = Sector(((0, 1),), {0: i, 1: 0}, (0,))
        bill = s.work(s.evolve(n), [0])
        prices.append((bill["field"], bill["exchange"]))
    work = row["mean_work"]
    np.testing.assert_allclose(
        [work["active_field"], work["exchange"]],
        np.mean(prices, axis=0),
        rtol=0,
        atol=1e-13,
    )
    np.testing.assert_allclose(
        [work["held_field"], work["total"]],
        [97 / 90, 97 / 90 + 3 * pi / 2],
        rtol=0,
        atol=1e-13,
    )
    # B, complete held reference, electric link in a three-value basis.
    psi = np.zeros((5, 5, 3), complex)
    a = cell.route(n)[1]
    for k, link in enumerate([0, 0, 0, 1, 2]):
        psi[k, k, link] = abs(a[k]) / np.sqrt(5)
    bell = np.eye(5) / np.sqrt(5)
    no_link = np.linalg.norm(np.einsum("ij,ijk->k", bell, psi)) ** 2
    marked = np.zeros_like(psi)
    for k in range(5):
        marked[k, k] = np.roll(psi[k, k], -[0, 0, 0, 1, 2][k])
    joined = abs(np.vdot(bell, marked[:, :, 0])) ** 2
    np.testing.assert_allclose(
        [
            row["no_link"]["pass_joint"],
            row["arrived"]["pass_joint"],
            row["arrived"]["total"],
        ],
        [no_link, joined, np.linalg.norm(psi) ** 2],
        atol=1e-13,
        rtol=0,
    )
    assert (
        row["bare_given_arrival"] < 0.441 < 0.999999 < row["dressed_given_arrival"] < 1
    )
    assert row["price_omitted"]["pass_joint"] < 0.993
    assert row["uncorrected"]["pass_joint"] < 0.995
    for branch in ("stayed", "arrived", "no_link"):
        x = row[branch]
        assert min(x.values()) >= 0
        np.testing.assert_allclose(
            x["pass_joint"] + x["miss_joint"], x["total"], atol=1e-14
        )
    np.testing.assert_allclose(row["arrived"]["total"] + row["stayed"]["total"], 1)
    c = row["conclusive"]
    np.testing.assert_allclose(c["success"] + c["arrival_refused"] + c["no_arrival"], 1)
    np.testing.assert_allclose(
        [c["bare_given_success"], c["mark_label_given_success"]], [11 / 25, 1 / 5]
    )
    # The conclusive inverse intertwines every matrix unit, including
    # coherences across the weak doublet. A flux mark kills them.
    assert 0.99718 < c["success"] < 0.99719
    filt = np.diag(np.sqrt(c["success"]) / a)
    assert np.linalg.norm(filt, ord=2) < 1 + 1e-13
    v = filt @ np.diag(a)
    for m in np.eye(25).reshape(-1, 5, 5):
        np.testing.assert_allclose(v @ m @ v.conj().T, c["success"] * m, atol=1e-13)


def test_accessible_current_and_supplied_control():
    c = cell.current()
    assert c["resolved_effect_rank"] == 3 and c["traceless_rank"] == 2
    control = c["supplied_port_control"]
    assert control["rank"] == 12 and control["centre_removed"] == 11
    assert control["bracket_pairs"] == 66 and control["bracket_rank"] == 11
    assert control["fixed_flux_dimension"] == 10
    h = np.array(cell.port_service())
    assert np.linalg.matrix_rank(h.reshape(12, -1)) == 12
    assert (
        np.linalg.matrix_rank(
            np.array([a @ b - b @ a for a, b in combinations(h, 2)]).reshape(66, -1),
            tol=1e-10,
        )
        == 11
    )
    # Only the weak off-diagonal directions exchange different charges.
    assert np.linalg.matrix_rank(np.c_[h[:, 3, 4].real, h[:, 3, 4].imag]) == 2
    np.testing.assert_allclose(h[:, :3, 3:], 0, atol=1e-13)
    # Supplied SU(3) x SU(2) x U(1), never a generated v4 action.
    for k in range(12):
        z = np.exp(1j * pi * k / 6)
        assert bool(abs(np.linalg.det(z**-2 * np.eye(3)) - 1) < 1e-12) == (k % 2 == 0)
        assert bool(abs(np.linalg.det(z**3 * np.eye(2)) - 1) < 1e-12) == (k % 2 == 0)


def test_separate_configured_code_and_spin_one_control():
    from model.experiments.interval_echo_gauge.port_phases.exact_bands import certify

    result = certify()
    assert [b["leading_rank"] for b in result["exact_leading_bands"]] == [3, 2]
    assert (
        result["prime"] == 41
        and result["compressed_current_gram_determinant_mod_prime"] == 1
    )
    up = np.sqrt(2) * np.diag(np.ones(2), 1)
    x, y, z = (up + up.T) / 2, (up - up.T) / (2j), np.diag([1, 0, -1])
    np.testing.assert_allclose(x @ x + y @ y + z @ z, 2 * np.eye(3), atol=1e-13)
