"""All eight strict histories propagated on seams and faces, without mode clocks."""

from itertools import combinations, product
from pathlib import Path
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire

BITS = np.array(list(product(range(2), repeat=3)))
PAIRS = [(1, 3), (10, 11), (25, 66)]
SETTINGS = ("XZZ", "XYY", "YZY", "YYZ")


def read(angles, z):
    # Pointer density after each corrected reset flag has been included.
    gram = z.T @ z.conj()
    radii = np.diag(gram).real / 2
    rho = (
        np.exp(
            gram
            - radii[:, None]
            - radii[None, :]
            + 1j * (angles[:, None] - angles[None, :])
        )
        / 8
    )
    assert abs(gram.imag).max() < 1e-10
    # Project onto the eight actual three-station signs at each setting.
    x = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    basis = {"Z": np.eye(2), "X": x, "Y": x * [1, -1j]}
    ans = []
    for axes in SETTINGS:
        transform = np.ones((8, 8), dtype=complex)
        for axis, i in zip(axes, (1, 0, 2), strict=True):
            transform *= basis[axis][BITS[:, i, None], BITS[None, :, i]]
        probs = (transform @ rho @ transform.conj().T).diagonal().real
        assert min(probs) > -1e-12 and abs(probs.sum() - 1) < 1e-12
        ans.append(probs @ (-1) ** BITS.sum(axis=1))
    return np.array(ans)


def calibrate():
    chart, C, area, D, strict, sha = acquire.chart(1)
    assert sorted(strict.items()) == [(pair, 1) for pair in PAIRS]
    sites = [chart.seams.index(edge) for edge in PAIRS]
    C, D = C.toarray(), D.toarray()
    J = np.zeros((len(C), 8))
    J[sites] = 3 * BITS.T
    # Solve Gauss plus zero circulation for the initial inventory and three
    # independent unit writes. Use two disjoint choices of compensators.
    occupied = {x for edge in PAIRS for x in edge}
    free = [i for i in chart.owners if i not in occupied]
    q = np.zeros((len(D), 2))
    q[[a for a, _ in PAIRS]] = -3
    q[free[:9], 0] = 1
    q[free[-9:], 1] = 1
    sources = np.column_stack([q, D[:, sites]])
    rhs = np.vstack([sources, np.zeros((C.shape[1], 5))])
    system = np.vstack([D, C.T])
    sol = np.linalg.lstsq(system, rhs, rcond=None)[0]
    np.testing.assert_allclose(system @ sol, rhs, atol=1e-13)
    e = sol[:, :2]
    P = sol[sites, 2:]
    assert abs(e[sites, 0] - e[sites, 1]).max() > 0.1

    # Only at the final comparison use the oscillator metric for overlaps.
    k, U = np.linalg.eigh((C / area) @ C.T)
    U = U[:, k > 1e-8]
    k = k[k > 1e-8, None]
    assert len(k) == 26
    nu = np.sqrt(k * (1 - k / 36))
    E = np.zeros_like(J)
    phi = np.zeros((len(area), 8))
    theta = np.zeros((8, 2), dtype=np.longdouble)
    constant = (J * J).sum(axis=0)[:, None] + 2 * J.T @ e
    records = {}
    for n in range(1, 55475):
        # Direct c4 increment before c2 updates, as in capture/PROOF.md.
        theta -= (constant + (J * E).sum(axis=0)[:, None]) / 108
        phi -= C.T @ (E + J) / 3
        E += C @ (phi / area[:, None]) / 3
        if n not in (1, 55474):
            continue
        assert abs(D @ E).max() < 1e-10
        assert abs(phi.sum(axis=0)).max() < 1e-10
        x = U.T @ E / np.sqrt(k)
        p = U.T @ C @ (phi / area[:, None]) / np.sqrt(k)
        z = (nu * x + 1j * (p - k * x / 6)) / np.sqrt(36 * nu)
        shifts = n * (9 * P.diagonal()[:, None] + 6 * e[sites]) / 108
        for i, j in combinations(range(3), 2):
            target = np.pi if 1 in (i, j) else 0
            residual = np.angle(np.exp(1j * (-n * P[i, j] / 6 - target)))
            shifts[[i, j]] -= residual / 2
        angles = np.array(theta + BITS @ shifts, dtype=float)
        signs = [read(a, z) for a in angles.T]
        np.testing.assert_allclose(*signs, rtol=0, atol=5e-10)
        records[n] = signs[0]
    # The receipt numbers sorted links. The direct solve used archive order.
    return sha, [sorted(chart.seams).index(edge) for edge in PAIRS], records


def test_calibration():
    receipt = json.loads(Path(__file__).with_name("result.json").read_bytes())
    sha, sites, records = calibrate()
    expected = receipt["native"]
    assert receipt["archive_sha256"] == sha
    assert receipt["manifest_sha256"] == acquire.PINS[0]
    assert expected["seams"] == sites
    assert expected["contacts"] == [list(edge) for edge in PAIRS]
    assert expected["currents"] == [3] * 3
    assert expected["center"] == 1 and expected["wait"] == 55474
    goal = np.array(expected["products"]) / receipt["unit"]
    np.testing.assert_allclose(records[55474], goal, rtol=0, atol=1e-9)
    witness = np.array([1, -1, 1, 1])
    assert records[55474] @ witness > expected["lower"] / receipt["unit"] > 3.4
    assert abs(records[1] @ witness) < 2
