"""Audit a bound-cluster mass scan with labelled stocks, an infinite-chain solution and phase intervals."""

import argparse
from itertools import combinations, permutations
import json
from math import acosh, cos, pi, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "composite-inertia.json"
OUT = HERE / "independent-composite-check.json"


def labelled_guide(length, n, antisymmetric):
    # Physical position of each coloured label; no sorting of occupied positions or permutation-sign transport.
    pos = list(permutations(range(length), n))
    index = {p: i for i, p in enumerate(pos)}
    rows, cols, data = [], [], []
    pr, pc, pv = [], [], []
    identity = 1 if not antisymmetric else -1
    for row, p in enumerate(pos):
        word = [-1] * length
        for label, site in enumerate(p):
            word[site] = label
        diagonal = 0.0
        for i, a in enumerate(word):
            j = (i + 1) % length
            b = word[j]
            if a == b:
                continue
            q = list(p)
            if a >= 0:
                q[a] = j
            if b >= 0:
                q[b] = i
            diagonal += 0.5 + 8 * ((a >= 0) != (b >= 0))
            rows.append(row)
            cols.append(index[tuple(q)])
            data.append(-0.5)
        rows.append(row)
        cols.append(row)
        data.append(diagonal)
        # Positive permutation-symmetry penalties annihilate the requested label-symmetry subspace.
        for a, b in combinations(range(n), 2):
            q = list(p)
            q[a], q[b] = q[b], q[a]
            pr.extend((row, row))
            pc.extend((row, index[tuple(q)]))
            pv.extend((32.0, -identity * 32.0))
    shape = (len(pos), len(pos))
    physical = coo_matrix((data, (rows, cols)), shape=shape).tocsr()
    penalty = coo_matrix((pv, (pr, pc)), shape=shape).tocsr()
    relative = [p for p in pos if p[0] == 0]
    return physical, penalty, index, relative


def mode(h, penalty, index, relative, length, j):
    rows, cols, data = [], [], []
    for col, origin in enumerate(relative):
        for shift in range(length):
            moved = tuple((v + shift) % length for v in origin)
            rows.append(index[moved])
            cols.append(col)
            data.append(np.exp(2j * pi * j * shift / length) / sqrt(length))
    b = coo_matrix((data, (rows, cols)), shape=(len(index), len(relative))).tocsr()
    small = (b.conj().T @ (h + penalty) @ b).tocsr()
    if len(relative) < 12:
        energies, vectors = np.linalg.eigh(small.toarray())
    else:
        energies, vectors = eigsh(
            small,
            k=1,
            which="SA",
            tol=1e-13,
            v0=np.random.default_rng(312).normal(size=len(relative)),
        )
    wave = b @ vectors[:, 0]
    assert np.linalg.norm(penalty @ wave) < 1e-9
    assert np.linalg.norm(h @ wave - energies[0] * wave) < 1e-9
    return float(energies[0])


def band(n, anti, k):
    if anti:
        assert n == 2
        return 18 - cos(k / 2) ** 2 / 16
    gamma = acosh(17)
    # Stable version of the nearest-neighbour droplet energy.
    return 17 - (sinh((n - 1) * gamma) + cos(k) * sinh(gamma)) / sinh(n * gamma)


def phase_interval(quadratures, times, shots, phase_error):
    bounds = (-pi, pi)
    largest_multiplier_error = 0
    for (x, y), t in zip(quadratures, times, strict=True):
        phase = np.arctan2(2 * y / shots - 1, 2 * x / shots - 1)
        lo, hi = bounds
        start = int(np.ceil((lo * t - phase - phase_error) / (2 * pi)))
        end = int(np.floor((hi * t - phase + phase_error) / (2 * pi)))
        assert start == end
        middle = (phase + 2 * pi * start) / t
        largest_multiplier_error = max(
            largest_multiplier_error, abs(middle * t - phase - 2 * pi * start)
        )
        bounds = (max(lo, middle - phase_error / t), min(hi, middle + phase_error / t))
        assert bounds[0] <= bounds[1]
    return bounds, largest_multiplier_error


def audit():
    report = json.loads(SOURCE.read_bytes())
    rho = acosh(17)
    exact = {
        "symmetric_powers": [round(sinh(n * rho) / sinh(rho)) for n in range(1, 9)],
        "antisymmetric_pair": 32,
    }
    evaluations = []
    for p in report["panels"]:
        L = p["ports"]
        n = p["stocks"]
        anti = p["weak_sector"] == "singlet"
        k = 2 * pi / L
        Js = (-2, -1, 0, 1, 2)
        published = [
            p["zero_momentum_energy"] if j == 0 else p["sectors"][str(j)]["line"]
            for j in Js
        ]
        predicted = [band(n, anti, k * j) for j in Js]
        fresh = None
        if L == 10 or (L == 18 and n <= 2):
            h, penalty, index, relative = labelled_guide(L, n, anti)
            fresh = [mode(h, penalty, index, relative, L, j) for j in Js]
            assert np.allclose(fresh, published, rtol=0, atol=1e-9)
        gaps = np.asarray(published) - published[2]
        curvature = (np.array([-1.0, 16.0, 0.0, 16.0, -1.0]) @ gaps) / (12 * k * k)
        empirical = p["finite_inertia_99_low_est_high"]
        assert empirical[0] <= 1 / curvature <= empirical[-1]
        interval_widths = []
        for j in (-2, -1, 1, 2):
            record = p["sectors"][str(j)]
            bounds, _ = phase_interval(
                record["xy_clicks"],
                report["ramsey_exposures"],
                report["replicas_per_quadrature"],
                report["joint_99_phase_error"],
            )
            assert bounds[0] <= record["line_minus_rest"] <= bounds[1]
            interval_widths.append(bounds[1] - bounds[0])
        evaluations.append(
            {
                "ports": L,
                "stocks": n,
                "sector": p["weak_sector"],
                "max_abs_labelled_solver_difference": None
                if fresh is None
                else round(max(abs(e - f) for e, f in zip(fresh, published)), 13),
                "max_abs_finite_line_minus_infinite_band": round(
                    max(abs(e - f) for e, f in zip(predicted, published)), 13
                ),
                "infinite_curvature_inertia": (
                    32 if anti else exact["symmetric_powers"][n - 1]
                ),
                "finite_measured_momentum_inertia_without_draw_noise": round(
                    1 / curvature, 7
                ),
                "largest_final_phase_gap_interval_width": round(
                    float(max(interval_widths)), 14
                ),
            }
        )
    return {
        "infinite_chain_inertias": exact,
        "examined_momentum_sectors": [-2, -1, 0, 1, 2],
        "labelled_physical_reference": "Each physical seam literally swaps whatever is at its two ends; translation shifts every labelled site without reordering or a crossing sign. An independent positive label-exchange penalty isolates the requested representation and vanishes on the returned eigenvector.",
        "ramsey": "Independent interval intersection over every allowed 2π winding, initialized on [-π,π]. Integer exposures alone have a shared 2π alias outside this prior branch. This is a same-generator spectral comparison under controlled clock exposure.",
        "evaluations": evaluations,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    packed = json.dumps(audit(), separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(packed) != json.loads(OUT.read_bytes()):
            raise ValueError("Independent band check differs")
        print(
            "Verified three analytic controls, 40 unsorted-label momentum spectra and 60 phase-interval exclusions."
        )
    else:
        print(packed)
