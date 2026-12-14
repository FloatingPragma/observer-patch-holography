"""Independent port, support, long-path, and timing controls for echo_depth."""

import json
from math import comb, log
import numpy as np

from . import echo_depth as m, port_pulse
from ..row_26 import six_radii as s, fourth_signal as f
from ..row_26.history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_record_and_three_changes():
    compare(m.read(), DATA)
    for name, rho in s.launches():
        trial = DATA["cases"][name]
        actual = np.einsum("ijk,kj->i", s.P, rho - np.eye(6) / 6)[:3]
        assert np.max(abs(actual * f.T - trial["inferred"])) < 1e-14
        assert abs(np.diff(trial["held_seven"])[0]) < 1e-14
    near = DATA["cases"]["inner"]
    expected = np.array([-1 / 6, (np.sqrt(3) - 2) / 48, 1 / 48])
    hits = np.array(near["central_windows"])
    assert np.max(abs(hits[:, 2] - hits[:, 0] - expected * f.T)) < 1e-14
    assert max(abs(np.array(near["near_one_pulse"]) - 1 / 3)) < 1e-14
    assert abs(near["near_late"][2] - near["near_late"][0] + f.T / 48) < 1e-14
    assert DATA["zero_exchange"] == [1 / 3] * 3


def test_full_port():
    # A physical port ray, not a phase assigned by holder index. Propagate
    # all words together, including the other active contacts at every stop.
    p, q, _ = port_pulse.rays()
    assert abs(np.vdot(p, q)) < 1e-14
    basis = np.column_stack(
        [product([p if j == i else q for j in range(6)]) for i in range(6)]
    )
    for site, steps, extra in [
        (0, 7, False),
        (1, 3, True),
        (1, 4, False),
        (2, 1, False),
    ]:
        rows = s.ROWS[site]
        for sign in (-1, 0, 1):
            x = basis.copy()
            for c in range(steps):
                if not c or (extra and c == 1):
                    angle = m.ANG * (sign if not c else 1)
                    x[rows] = np.einsum(
                        "ij,jkl->ikl", port_pulse.exposure(angle), x[rows]
                    )
                for link in range((site + c) % 2, 5, 2):
                    x = (x + 1j * x[s.SWAP[link]]) / (1 + 1j)
                y = np.einsum("i,ijk->jk", p.conj(), x[rows])
                op = y.conj().T @ y
                for _, rho in s.launches():
                    dx = rho - np.eye(6) / 6
                    predicted = m.local(
                        dx, site, c + 1, extra=(1,) if extra else (), reference=0
                    )
                    assert abs(np.trace(op @ dx) - predicted[sign + 1]) < 1e-13


def product(rays):
    result = np.ones(1)
    for ray in rays:
        result = np.kron(result, ray)
    return result


def test_blind_halves_and_diagonal_control():
    rho = dict(s.launches())["inner"] - np.eye(6) / 6
    for u in (s.A, s.B):
        assert np.max(abs(u @ rho @ u.conj().T - rho)) < 1e-15
    ids = 3 ** np.arange(5, -1, -1)
    whole = np.zeros((729, 729))
    whole[np.ix_(ids, ids)] = rho
    halves = whole.reshape(27, 27, 27, 27)
    for start in (0, 1):
        assert not halves.trace(axis1=start, axis2=start + 2).any()
    # Diagonal in the transported port frame, invariant through every turn.
    p = (1 + f.AMP * f.shared() / 15) / 729
    for perm in s.SWAP:
        assert np.array_equal(p, p[perm])
    for site in (0, 1, 2):
        assert abs(p[s.ROWS[site][1]].sum() - DATA["shared_diagonal_hit"]) < 1e-14


def test_endpoint_kernel():
    # Exact dyadic amplitudes, independent two-site block update.
    for n in range(2, 25, 2):
        a = (1 - 1j) / 2
        b = a.conjugate()
        u = np.eye(n, dtype=complex)
        for tick in range(n):
            for j in range(tick % 2, n - 1, 2):
                u[[j, j + 1]] = np.array([[a, b], [b, a]]) @ u[[j, j + 1]]
            if tick % 2:
                continue
            k = tick // 2 + 1
            h = k // 2
            assert u[0, 0] == a * comb(2 * h, h) / 4**h
            assert u[0, tick + 1] == b ** (tick + 1)
            assert not u[0, tick + 2 :].any()


def test_clock_control():
    # Port writes in both directions on the whole two-site basis. Start the
    # receiver in an arbitrary (even coherent) state after replacement.
    sw = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    u = (np.eye(9) + 1j * sw) / (1 + 1j)
    eye = np.eye(3)
    x = np.array([1, 2j, -3])
    r = np.outer(x, x.conj()) / 14
    for outbound in (False, True):

        def pair(left, right, outbound=outbound):
            return np.kron(left, right) if outbound else np.kron(right, left)

        for g, name in ((u, "aligned"), (np.eye(9), "zero_exchange")):
            for mode in ("blank", name):
                hits = []
                for ray in eye:
                    p = np.outer(ray, ray)
                    rho = g @ pair(eye / 3 if mode == "blank" else p, r) @ g.conj().T
                    hits.append(np.trace(pair(eye, p) @ rho).real)
                assert abs(np.mean(hits) - DATA["two_way"][mode]) < 1e-14
    k = 2**20
    assert 0 < m.clock(k) < 0.000003815
    assert abs(m.clock(k) - 2 * log((k + 1) / (k - 1))) < 1e-14
    # Common static timing assignment at the limiting offset (zero transit).
    u, v = k - 1, k + 1
    assert -v + k * (v - u) == u
    assert -v + k * (v + 1 - u) > u


def test_weak_tags():
    # Independent forward evolution on a non-product input, including the
    # two unrecorded write choices. Average every label and keep both ends.
    ket = np.arange(9) + 1j * np.arange(8, -1, -1)
    x = np.outer(ket, ket.conj()) / np.vdot(ket, ket)
    eye = np.eye(3)
    rot = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    for r, h in [(0.0, 1.0), (1 / 64, 1 / 64), (0.35, 0.27), (1.0, 1.0)]:
        for angle in (np.pi / 4, 0.0, np.pi / 6):
            u = np.cos(angle) * np.eye(9) + 1j * np.sin(angle) * rot
            total = np.zeros(2)
            for a in range(3):
                for b in range(3):
                    pa, pb = np.diag(eye[a]), np.diag(eye[b])
                    y = x.reshape(3, 3, 3, 3)
                    rho = (
                        (1 - r) ** 2 * x
                        + r**2 * np.kron(pa, pb)
                        + r
                        * (1 - r)
                        * (
                            np.kron(pa, y.trace(axis1=0, axis2=2))
                            + np.kron(y.trace(axis1=1, axis2=3), pb)
                        )
                    )
                    rho = u @ rho @ u.conj().T
                    total += (1 - h) / 27 + h * np.array(
                        [
                            np.trace(rho @ op).real
                            for op in (np.kron(pb, eye), np.kron(eye, pa))
                        ]
                    ) / 9
            assert np.max(abs(total - m.timed_tags(r, h, angle))) < 1e-14


def test_each_cyclic_distance_has_its_own_earliest_window():
    # Pure stationary perturbations, no pulse inversion or calibrated
    # data from the three named six-holder launches.
    for n in range(2, 17, 2):
        order = [0, *range(1, n, 2), *range(n - 2, 0, -2)]
        pos = np.argsort(order)
        gap = abs(pos[:, None] - pos[None, :])
        for j in range(1, n // 2 + 1):
            D = (np.minimum(gap, n - gap) == j).astype(float)
            for u in m.gates(n):
                assert np.array_equal(u @ D, D @ u)
            assert not D[:j, :j].any()
            # No signal on the previously available half-window.
            short = m.local(D, 0, 2 * j - 2, reference=0)
            assert abs(short).max() < 1e-14
            minus, zero, plus = m.local(D, 0, 2 * j - 1, reference=0)
            h = j // 2
            kernel = (-1j / 2) ** j * comb(2 * h, h) / 4**h
            assert abs((plus - minus) + 4 * np.sin(m.ANG) * kernel.imag) < 1e-14
            assert (
                abs((plus + minus - 2 * zero) - 4 * (np.cos(m.ANG) - 1) * kernel.real)
                < 1e-14
            )
            assert max(abs(plus), abs(minus)) > 1e-5
