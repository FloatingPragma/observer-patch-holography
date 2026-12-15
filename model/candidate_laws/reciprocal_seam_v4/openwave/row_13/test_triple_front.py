"""Native unmonitored checks of the triple obstruction."""

import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import triple_front as m


def test_sharp_bound_and_first_seven_control():
    holders, times, _ = m.work_order.chart()
    # No route out before A8. 217 is reached at D4, 224 at E5.
    left = 217
    path = holders[left:225]
    labels = dict.fromkeys(path, 0)
    labels.update(zip(path[2:7:2], [5, 1, 2], strict=True))
    sector = Sector(
        list(zip(path[:-1], path[1:], strict=True)),
        labels,
        [-3, -3, -6, -6, -5, -5, -4],
    )
    words = np.array(sector.words)[:, [sector.owners.index(i) for i in path]]
    pos = np.nonzero(words)[1].reshape(-1, 3) + left
    launch = (pos[:, 0] >= 219) & (pos[:, 2] <= 223)
    assert launch.sum() == 60
    u = np.eye(len(launch), dtype=complex)[:, launch]
    gram = np.zeros((60, 60), complex)

    # Preimage of middle charge at 221, outer pair at 219 and 223 before B's left turn.
    def step(active):
        return expm(-1j * sector._generator(active))

    control = (
        step([220 - left]).conj().T @ step([221 - left]).conj().T @ sector.launch()
    )
    assert np.linalg.norm(control[~launch]) < 1e-13
    for n in range(8):
        active = np.flatnonzero(times[left:224] == n % 7)
        evolve = step(active)
        u = evolve @ u
        control = evolve @ control
        hits = (words[:, active] != 0) & (words[:, active + 1] != 0)
        hit = hits.any(axis=1)
        p = np.linalg.norm(control[hit]) ** 2
        if n < 7:
            assert p < 1e-25
        else:
            assert 0.49 < p <= 0.500001
        if n + 1 in m.STOPS:
            j = np.array(m.STOPS[n + 1]) - left
            seen = ((words[:, j] != 0) & (words[:, j + 1] != 0)).any(axis=1)
            gram += u[seen].conj().T @ u[seen] / 4
    least = np.linalg.eigvalsh(gram)[0]
    assert 0.0246615087 < least < 0.0246615088


def test_odd_number_of_simultaneous_turns():
    # Exponentiate each native active block without splitting orientation amplitudes.
    receipt = m.read()
    assert receipt == json.loads(m.OUT.read_text())
    sites = list(product((0, 1), repeat=3))
    eye = np.eye(8)
    swap = sum(
        eye[[sites.index(v[:i] + (1 - v[i],) + v[i + 1 :]) for v in sites]]
        for i in range(3)
    )
    e = np.array(sites)
    for word in m.NAMES:
        flux = -3 + np.r_[0, np.cumsum([1 if x == "C" else -3 for x in word])]
        price = e @ (-np.diff(flux**2)) / 108
        op = expm(-1j * (np.diag(price) + np.pi / 4 * (3 * eye - swap)))
        same = op[np.ix_([0, 7], [0, 7])]
        top = receipt["orders"][word]["all_same_side_upper"] / m.SCALE
        p = same.conj().T @ same
        assert top - 1 / m.SCALE < p[0, 0].real < top < 0.250003
        np.testing.assert_allclose(p, p[0, 0].real * np.eye(2), rtol=0, atol=1e-14)
