"""Checks of the modular certificate, packet dynamics and smooth coefficient."""

import json

import numpy as np
from scipy.sparse import csr_matrix, identity
from scipy.sparse.linalg import expm_multiply, splu

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.band_drift import (
    band,
    static,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.band_drift.measure import (
    HERE,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.sphere import (
    Survey,
)


def data():
    return json.loads((HERE / "readings.json").read_bytes())


def det(M):
    """Modular determinant by direct row elimination in a different order."""
    p = static.P
    order = np.argsort(splu(M.tocsc(), permc_spec="COLAMD").perm_c)
    A = M[order, :][:, order].toarray().astype(np.int64)
    out = 1
    for i in range(len(A)):
        js = np.flatnonzero(A[i + 1 :, i]) + i + 1
        k = np.ix_(js, js)
        pivot = int(A[i, i])
        v = (A[js, i] * pow(pivot, -1, p)) % p
        A[k] = (A[k] - np.outer(v, A[i, js])) % p
        out = out * pivot % p
    return out


def test_energy_by_rank_one_determinants():
    s = Survey(4)
    residue = static.phases(s)
    u, v = np.asarray(s.full.seams).T
    M = csr_matrix((np.ones(len(u)), (u, v)), shape=(len(s.g),) * 2)
    # Different ground and no selected-inverse recursion.
    L = (3 * identity(len(s.g)) - M - M.T).tocsr()[1:, 1:]
    p = static.P
    denominator = pow(det(L), -1, p)
    for k, q in enumerate((1, -3)):
        values = []
        for i in (10, 57):
            x = np.zeros(len(s.g))
            x[list(static.BALANCE)] = (1, 1, -2 - q)
            x[i] = q
            v = csr_matrix(x[1:, None])
            values.append((det(L + v @ v.T) * denominator - 1) % p)
        assert (values[0] - values[1]) % p == (residue[10, k] - residue[57, k]) % p


def test_release_and_clock():
    d = data()
    control = d["contact"]["readings"]
    assert control[0]["ordinary"] == control[0]["remove_static_phase"]
    assert (
        control[-1]["ordinary"][1]
        < 1.2e-13
        < 5.9e-6
        < control[-1]["remove_static_phase"][0]
    )
    for r in d["packets"]:
        for q, z in r["signals"].items():
            if q == "0":
                assert abs(z["inward"]) < 1e-13
                continue
            near, far = z["side_means"]
            direct = 2 * z["shifts"][0] / d["times"][0] ** 2
            forecast = (near - far) * z["radial_mobility"] / (2 * band.HEIGHT)
            assert abs(direct / z["inward"] - 1) < 0.002
            assert abs(forecast / direct - 1) < 0.07
        a, b = r["clocks"]["lower"], r["clocks"]["double"]
        assert abs(b["phase"] - a["phase"] - 24) < 1.0e-7
        assert a["log_phase_gradient"] > 100 * b["log_phase_gradient"] > 0
    coldest = d["packets"][-1]["signals"]
    assert abs(coldest["-3"]["predicted"] / coldest["-3"]["inward"] - 1) < 0.0015
    assert coldest["-3"]["inward"] > 8 * coldest["1"]["inward"]
    optical = json.loads((HERE.parent / "energy/energy.json").read_bytes())
    for check, entry in zip(d["control"], optical["cones"]):
        assert entry["wall"] == check["wall"]
        assert abs(entry["ratio"] - check["energy_ratio"]) < 1.0e-8
        assert check["motion"]["-3"]["ratio"] > 2.5 > check["energy_ratio"]


def smooth_drift(w):
    """Explicit honeycomb. Supply only the leading angular cost and the flat term."""
    smooth = data()["smooth"]
    A, D = smooth["A"], smooth["D"]
    tag = smooth["limits"]["lower"]
    h, t = tag["h"], tag["flat_hop"]
    R = 2 * w * w
    d = band.HEIGHT
    j = int(1.5 * w) + 6
    m, n = np.mgrid[-j : j + 1, -j : j + 1].reshape(2, -1)
    count = len(m)
    x = np.tile(m + 0.5 * n, 2)
    y = np.r_[d * (n + 2 / 3), d * (n - 2 / 3)]
    psi = np.maximum(0, 1 - (x * x + y * y) / w**2) ** 3
    psi /= np.linalg.norm(psi)
    H = csr_matrix((2 * count,) * 2)
    for dm, dn in ((0, 1), (-1, 1), (-1, 2)):
        i = np.flatnonzero((m + dm >= -j) & (n + dn <= j))
        b = i + count + dm * (2 * j + 1) + dn
        X, Y = (x[i] + x[b]) / 2, R + (y[i] + y[b]) / 2
        radii = np.hypot(X, Y)
        cos2 = 3 * ((x[i] - x[b]) * X + (y[i] - y[b]) * Y) ** 2 / radii**2
        gains = t * np.exp(h * (D - A + 2 * A * cos2) / radii)
        H += csr_matrix((-gains / 2, (i, b)), shape=H.shape)
    H = H + H.T
    out = expm_multiply(-1j * H, psi)
    return -2 * R**2 * (abs(out) ** 2 @ y) / tag["acceleration"]


def test_smooth_limit_on_finite_motion():
    ratios = [smooth_drift(w) for w in (3, 6, 12, 24)]
    assert ratios == sorted(ratios)
    assert abs(1 - ratios[-1]) < 0.01
