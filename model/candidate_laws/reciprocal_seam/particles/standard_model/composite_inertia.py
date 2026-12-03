"""Can binding a charged weak stock to neutral stocks generate the observed mass hierarchy?"""

import argparse
from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
GUIDES = HERE.parents[1] / "openwave/row_02/charged-stock-guide.json"
RESULT = HERE / "composite-inertia.json"
SHOTS = 1 << 21
TIMES = tuple(2**k for k in range(21))
LEPTONS = (0.51099895069, 105.6583755, 1776.93)


def reordering(items, odd):
    return -1 if odd and sum(i > j for i, j in combinations(items, 2)) % 2 else 1


def guide_operator(length, n, odd):
    sites = list(combinations(range(length), n))
    index = {s: i for i, s in enumerate(sites)}
    ii, jj, v = [], [], []
    for row, s in enumerate(sites):
        inside = sum((i + 1) % length in s for i in s)
        boundary = 2 * (n - inside)
        ii.append(row)
        jj.append(row)
        v.append(8.5 * boundary + odd * inside)
        for pos, i in enumerate(s):
            for u in ((i - 1) % length, (i + 1) % length):
                if u not in s:
                    t = (*s[:pos], u, *s[pos + 1 :])
                    ii.append(row)
                    jj.append(index[tuple(sorted(t))])
                    v.append(-0.5 * reordering(t, odd))
    h = coo_matrix((v, (ii, jj)), shape=(len(sites), len(sites))).tocsr()
    assert (h - h.T).nnz == 0
    found = set()
    orbits = []
    for s in sites:
        if s in found:
            continue
        b = s
        phase = 1
        path = []
        while b not in found:
            found.add(b)
            path.append((index[b], phase))
            shifted = tuple((a + 1) % length for a in b)
            phase *= reordering(shifted, odd)
            b = tuple(sorted(shifted))
        assert b == s
        orbits.append((path, phase))
    return h, sites, orbits


def lowest(h, sites, orbits, length, j):
    k = 2 * pi * j / length
    rows, cols, val = [], [], []
    col = 0
    for path, cycle_sign in orbits:
        if abs(np.exp(-1j * k * len(path)) * cycle_sign - 1) > 1e-8:
            continue
        for t, (row, phase) in enumerate(path):
            rows.append(row)
            cols.append(col)
            val.append(np.exp(-1j * k * t) * phase / np.sqrt(len(path)))
        col += 1
    p = coo_matrix((val, (rows, cols)), shape=(len(sites), col)).tocsr()
    a = (p.T.conj() @ h @ p).tocsr()
    if col <= 12:
        e, v = np.linalg.eigh(a.toarray())
        e, v = e[0], v[:, 0]
    else:
        e, v = eigsh(
            a,
            k=1,
            which="SA",
            v0=np.random.default_rng(283).normal(size=col),
            tol=1e-13,
        )
        e, v = e[0], v[:, 0]
    wave = p @ v
    assert np.linalg.norm(h @ wave - e * wave) < 1e-9
    contiguous = np.array(
        [sum((i + 1) % length not in s for i in s) == 1 for s in sites]
    )
    return float(e), float(np.sum(abs(wave[contiguous]) ** 2))


def ramsey(gap, rng):
    reads = []
    prev = 0
    for t in TIMES:
        phase = t * gap
        x = rng.binomial(SHOTS, (1 + np.cos(phase)) / 2)
        y = rng.binomial(SHOTS, (1 + np.sin(phase)) / 2)
        raw = float(np.arctan2(2 * y / SHOTS - 1, 2 * x / SHOTS - 1))
        wrapped = round((t * prev - raw) / (2 * pi))
        prev = (raw + 2 * pi * wrapped) / t
        reads.append([int(x), int(y)])
    return prev, reads


def run():
    rng = np.random.default_rng(202612037)
    survey = json.loads(GUIDES.read_bytes())["two_booked_guides"]
    lengths = [10] + [len(s["guide_coordinates"]) for s in survey]
    assert lengths == [10, 18, 30]
    panels = []
    # Hoeffding error on every X/Y component in this search; bounding phase via the unit circle.
    tests = len(lengths) * 5 * 4 * len(TIMES) * 2
    component = np.sqrt(2 * np.log(2 * tests / 0.01) / SHOTS)
    phase_error = np.arcsin(np.sqrt(2) * component)
    assert 3 * phase_error < pi
    for length in lengths:
        for n, odd in ((1, False), (2, False), (2, True), (3, False), (4, False)):
            h, sites, orbits = guide_operator(length, n, odd)
            base, c = lowest(h, sites, orbits, length, 0)
            k = 2 * pi / length
            deltas = {}
            read = {}
            for j in (-2, -1, 1, 2):
                e, w = lowest(h, sites, orbits, length, j)
                d = e - base
                assert abs(d) < pi - phase_error
                measured, counts = ramsey(d, rng)
                deltas[j] = measured
                read[j] = {
                    "line": round(e, 12),
                    "line_minus_rest": round(d, 12),
                    "ramsey_fit": round(measured, 12),
                    "xy_clicks": counts,
                    "contiguous_weight": round(w, 9),
                }
            curvature = (16 * (deltas[1] + deltas[-1]) - (deltas[2] + deltas[-2])) / (
                12 * k**2
            )
            curvature_error = 34 * phase_error / (12 * k**2 * TIMES[-1])
            assert curvature > curvature_error
            panels.append(
                {
                    "ports": length,
                    "stocks": n,
                    "weak_sector": "singlet" if odd else "symmetric",
                    "weak_isospin": 0 if odd else n / 2,
                    "hypercharge": -n / 2,
                    "electric_charge": -1,
                    "spin": "physical spin unresolved",
                    "zero_momentum_energy": round(base, 10),
                    "contiguous_weight_at_zero": round(c, 9),
                    "finite_inertia_99_low_est_high": [
                        round(float(x), 9)
                        for x in (
                            1 / (curvature + curvature_error),
                            1 / curvature,
                            1 / (curvature - curvature_error),
                        )
                    ],
                    "sectors": read,
                }
            )
    fit = []
    for L in lengths:
        selected = [x for x in panels if x["ports"] == L]
        anchor = selected[0]["finite_inertia_99_low_est_high"][1]
        for x in selected:
            mass = LEPTONS[0] * x["finite_inertia_99_low_est_high"][1] / anchor
            fit.append(
                {
                    "ports": L,
                    "stocks": x["stocks"],
                    "weak_sector": x["weak_sector"],
                    "conditional_MeV_per_c2": round(mass, 7),
                    "muon_fraction": round(mass / LEPTONS[1], 7),
                    "tau_fraction": round(mass / LEPTONS[2], 7),
                }
            )
    return {
        "scope": "Fresh controlled weak cluster on uniform vacant guide. One lower and n-1 upper stocks; total electric charge -1, colour singlet. Coherent phase between lowest modes in two prescribed translation sectors. Entitlement to physical spin or a whole surface footprint is untested.",
        "guides": {
            "10": "registered local guide geometry",
            "intercell_births": [v["birth"] for v in survey],
        },
        "energy_unit": "exchange generator",
        "mass_unit": "hbar times seconds per exchange divided by squared metres per guide port",
        "ramsey_exposures": TIMES,
        "replicas_per_quadrature": SHOTS,
        "joint_99_phase_error": float(phase_error),
        "panels": panels,
        "electron_only_calibrations": fit,
        "PDG_MeV": LEPTONS,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False)
    if args.verify:
        if json.loads(result) != json.loads(RESULT.read_bytes()):
            raise ValueError("Composite spectra differ")
        print(
            "Verified 15 guide sectors, 60 phase series and one-input mass forecasts."
        )
    else:
        print(result)
