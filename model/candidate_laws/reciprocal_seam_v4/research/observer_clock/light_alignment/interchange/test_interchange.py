"""Tests of the physical histories, full field and positive-reserve calculation."""

from dataclasses import replace
from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import expm

from ..joint_price import bath
from ..lift import paths
from . import comparison, directions, fork, release, reserve, spectrum


@pytest.fixture(scope="module")
def results():
    return comparison.experiment()["banks"]


def test_exchange_price_and_live_charge_endpoints(results):
    for i, row in enumerate(results):
        hit, idle = row["exchange"], row["opposite"]
        assert hit["work"]["steps"] == 672 and hit["work"]["peak"] == 29
        assert hit["work"]["error"] < 4e-13
        assert abs(hit["mean"]+idle["mean"]-1) < 1e-12
        assert hit["interval"][0] > idle["interval"][1]
        assert hit["interval"][0] <= hit["mean"] <= hit["interval"][1]
        assert (.79 < hit["mean"] < .81) if i else (hit["mean"] > .999)
        neg, pos = row["signed"], row["plain"]
        assert 0 < neg["bounds"][0] < neg["bounds"][1] < .009
        assert .43 < pos["bounds"][0] < pos["bounds"][1] < 4/9
        assert pos["mean_work"][1] < neg["mean_work"][0]
        for tag in ("signed", "plain"):
            assert abs(row[tag]["total"]-1) < 1e-12
        for tag in ("high", "low"):
            bank = row[tag]
            assert bank["debit"]["success_floor"] > .15
            assert bank["interval"][1] < bank["second"]
            assert bank["debit"]["first_step"] == (22 if tag == "high" else 1)
            total = np.array(row["held"]["price"])+bank["debit"]["price"]
            assert total[0] <= bank["interval"][0] <= bank["interval"][1] <= total[1]
        assert .1984 < row["gap"][0] <= row["gap"][1] < .1986
        low, high = row["predicted"]["arrivals"]
        assert all(low <= p <= high for p in row["pulse"])
        assert abs(row["simultaneous"]-row["pulse"][0]) < 1e-8
        assert row["held"]["second_load"]["success_floor"] > .18
        assert abs(row["pulse"][0]-row["pulse"][1]) < 1e-8
    assert results[1]["gap"][1] < results[0]["gap"][0]
    assert results[0]["predicted"]["arrivals"][1] < results[1]["predicted"]["arrivals"][0]


def test_winding_in_full_memory_space():
    # Build the 6 x 16 occupied and memory system from individual spoke actions.
    # Label transport on a star is a change of basis at each terminal.
    eye = np.eye(2)
    for parallel in (True, False):
        transfers = []
        for j in range(3):
            block = fork.AXES[0 if parallel else j]
            for t in range(3):
                block = np.kron(block, fork.AXES[0] if j == t else eye)
            transfers.append(block)
        h = np.zeros((96, 96), complex)
        for i, source in enumerate(release.STATES):
            for j, target in enumerate(release.STATES):
                changed = np.flatnonzero(source != target)
                if len(changed) == 1:
                    h[16*i:16*i+16, 16*j:16*j+16] = -transfers[changed[0]]
        np.testing.assert_array_equal(np.count_nonzero(h, axis=1), 2)
        u = expm(-2j*bath.G*h)
        hit = u[48:64, :16]
        expected = 4/9 if parallel else 0
        np.testing.assert_allclose(hit.conj().T @ hit, expected*np.eye(16), atol=1e-13)
        # A memory which records the passage around the loop would fail this.
        cycle = np.eye(16)
        for e in transfers*2:
            cycle = e @ cycle
        np.testing.assert_array_equal(cycle, (1 if parallel else -1)*np.eye(16))


def test_all_label_inputs_and_endpoint_orders():
    book, _ = paths.prepare()
    swap = np.eye(4)[[0, 2, 1, 3]]
    for side in range(2):
        data = fork.junction(book, side)
        for order in permutations(data.ports[data.h]):
            revised = replace(data, ports={**data.ports, data.h: list(order)})
            for start in [data.h, data.a]:
                for enabled in (False, True):
                    action, peak = fork.compare(revised, start, enabled)
                    np.testing.assert_allclose(action, (-1 if enabled else 1)*swap, atol=1e-13)
                    assert 0 < peak <= 4
        with pytest.raises(ValueError):
            fork.branch(data, data.a, [2])
        with pytest.raises(ValueError):
            fork.close({data.h: fork.AXES[2]})


def test_direct_port_rule_and_frame_construction():
    rows = directions.compare()
    for i, result in enumerate(rows["actual"]):
        assert result["geometry"]["square"] < 1e-25
        assert result["aligned"] < 1e-24 and result["primary_error"] < 1e-11
        assert abs(result["rotated"]-(.200496531 if i else .000273973)) < 1e-8
        for group in rows["forecasts"]:
            assert group[i]["square"] < 1e-14
            assert group[i]["sine"] > .1
    with pytest.raises(ValueError):
        fork.frame([1., 0., 0.], [-1., 0., 0.])


def test_three_direction_law_without_exact_orthogonality():
    rng = np.random.default_rng(12061205)
    for _ in range(32):
        rows = rng.normal(size=(3, 3))
        rows /= np.linalg.norm(rows, axis=1, keepdims=True)
        a, b, c = np.einsum("ab,bij->aij", rows, fork.AXES)
        relative = np.linalg.matrix_power(c @ b @ a, 2)
        port = (np.eye(2)-relative)/2
        np.testing.assert_allclose(port.conj().T @ port, np.linalg.det(rows)**2*np.eye(2),
                                   atol=1e-13)
        basis = fork.frame(rows[0], rows[1])
        np.testing.assert_allclose(basis @ basis.T, np.eye(3), atol=1e-13)


def test_positive_register_refusals_and_coherent_return():
    rng = np.random.default_rng(12061205)
    u, _ = np.linalg.qr(rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6)))
    before = np.arange(6)
    after = .5+np.arange(6)*1.5
    for total in (0., 1., 4., 8.):
        gate = reserve.switch(u, before, after, total)
        k, m = np.sum(before <= total), np.sum(after <= total)
        assert gate.shape == (k+m,)*2
        np.testing.assert_allclose(gate.conj().T @ gate, np.eye(k+m), atol=1e-12)
        np.testing.assert_allclose(gate[:m, :k], u[:m, :k], atol=1e-13)
        if k and m:
            # Reuse an unmeasured store. At fixed total the elapsed phase
            # is common. A compensating register phase restores the signal.
            phase = np.exp(-2j*after[:m])*np.exp(-2j*(total-after[:m]))
            returned = gate[:m, :k].conj().T @ (phase*gate[:m, 0])
            assert abs(returned[0]-np.exp(-2j*total)*np.linalg.norm(u[:m, 0])**2) < 1e-12
            corrected = phase*np.exp(2j*(total-after[:m]))
            if m == 6:
                np.testing.assert_allclose(u.conj().T @ (corrected*u[:, 0]),
                                           u.conj().T @ (np.exp(-2j*after)*u[:, 0]), atol=1e-13)
    with pytest.raises(ValueError):
        reserve.allowance(30, 2)


def test_single_mode_against_a_direct_dense_generator():
    # One oscillator with 24 levels per placement. No reduced force basis.
    theta = .31
    shifts = np.array([0., .09, -.12, -.16, -.25, -.04])
    b = bath.Booking(np.array([theta]), release.STATES, np.linspace(.09, .12, 6),
                     shifts[None, :], release.FLIPS)
    n = 24
    destroy = np.diag(np.sqrt(np.arange(1, n)), 1)
    for sign in (-1, 1):
        a = np.roll(np.eye(6), 1, axis=1)
        a[5, 0] = sign
        h = np.kron(bath.G*(2*np.eye(6)-a-a.T), np.eye(n))
        for i, shift in enumerate(shifts):
            section = slice(n*i, n*(i+1))
            delta = destroy+shift*np.eye(n)
            h[section, section] += b.static[i]*np.eye(n)+theta*(delta.T @ delta)
        energy = np.linalg.eigvalsh(h)
        assert energy[1] >= spectrum.second(b, sign < 0)
        reduced = release.contact(b, np.eye(1), n-1, sign < 0)
        np.testing.assert_allclose(reduced.matrix.toarray(), h, atol=1e-13)
        solver = release.contact(b, np.eye(1), 3, sign < 0)
        small = np.zeros((6, 4), complex)
        small[0, 0] = 1.
        start = release.flight.Wave(small, 0.)
        answer = solver.count(solver.count(start))
        actual = expm(-2j*h)[:, 0].reshape(6, n)
        residual = actual.copy()
        residual[:, :4] -= answer.state
        assert np.linalg.norm(residual) < answer.error < .01
