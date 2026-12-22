"""Recover a joint modular record from independent native seam-generator spectra."""

import json
import math
from itertools import combinations
import numpy as np
from mpmath import iv
from scipy.spatial.transform import Rotation
from common import HERE, result
from horizon_records import determinant
from overlap import TURN, score
from regional_readout import ANGLE, P, V, X, pinch, words
from model.candidate_laws.mamenas_visser import candidate as law

BANK = 2**30
COORDS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def certify():
    golden = (1 + iv.sqrt(5)) / 2
    charts = []
    for sector, g in enumerate((golden, 1 - golden)):
        vectors = [
            (0, 1, g),
            (1, g, 0),
            (-1, -g, 0),
            (0, -1, -g),
            (1, -g, 0),
            (g, 0, 1),
            (-g, 0, -1),
            (-1, g, 0),
            (0, 1, -g),
            (g, 0, -1),
            (-g, 0, 1),
            (0, -1, g),
        ]
        vectors = [iv.matrix(v) for v in vectors]
        for port in range(12):
            effects = [iv.eye(3)]
            axes = []
            for e in law.LABELLING:
                if port not in e:
                    continue
                u, v = [vectors[p] for p in e]
                cross = iv.matrix(
                    [
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ]
                )
                w = -(iv.sqrt(2) * (u + v) + cross)
                w = w / iv.sqrt(sum(x * x for x in w))
                s = slice(3 * sector, 3 * sector + 3)
                rot = law.seam_kraus(e, math.sqrt(2))[sector][s, s].real
                a = Rotation.from_matrix(rot).as_rotvec()
                a /= np.linalg.norm(a)
                np.testing.assert_allclose(
                    [float(t.mid) for t in w], a, rtol=0, atol=2e-14
                )
                axes.append(list(w))
                effects.append(w * w.T)
            even = determinant([[eff[i, j] for i, j in COORDS] for eff in effects])
            nums = np.array([[float(x.mid) for x in row] for row in axes])
            # Select a large minor for the certificate; verify the selected determinant outwards.
            best = max(
                combinations(range(5), 3),
                key=lambda inds: round(abs(np.linalg.det(nums[list(inds)])), 9),
            )
            odd = determinant([axes[j] for j in best])
            assert even[0] * even[1] > 0 and odd[0] * odd[1] > 0
            charts.append(
                dict(
                    port=port,
                    sector=sector,
                    real_determinant=even,
                    three_axes=best,
                    imaginary_determinant=odd,
                )
            )
    return charts


def instruments(port, sector):
    # Each setting supplies the signed generator lines (-,0,+). The normalization
    # setting has a deterministic middle output. Unused outcomes are retained.
    eye = np.eye(3)
    effects = [np.stack([0 * eye, eye, 0 * eye])]
    for e in law.LABELLING:
        if port in e:
            s = slice(3 * sector, 3 * sector + 3)
            r = law.seam_kraus(e, np.sqrt(2))[sector][s, s].real
            n = Rotation.from_matrix(r).as_rotvec()
            n /= np.linalg.norm(n)
            j = 1j * law.hat(n)
            effects.append(np.stack([(j @ j - j) / 2, eye - j @ j, (j @ j + j) / 2]))
    effects = np.array(effects)
    zero = effects[:, 1].real
    mat = np.array([[p[i, j] for i, j in COORDS] for p in zero])
    coefficients = np.linalg.solve(mat.T, [P[i, j] for i, j in COORDS])
    np.testing.assert_allclose(
        np.einsum("i,ijk->jk", coefficients, zero), P, atol=2e-14
    )
    return effects, coefficients


def terminal(family):
    local = math.cos(ANGLE) * X + (1 if family == "plus" else -1) * math.sin(ANGLE) * V
    source = pinch(local, P)
    pair = []
    for k in range(5):
        a, b = [np.linalg.matrix_power(r, k) for r in TURN]
        pair.append((math.comb(4, k) / 16, a @ source @ a.T, b @ P @ b.T))
    return pair


def banks(pair, left, right, rng):
    datum = 0
    for w, a, b in pair:
        pa = np.einsum("soij,ji->so", left, a).real
        pb = np.einsum("soij,ji->so", right, b).real
        datum += w * np.einsum("ia,jb->ijab", pa, pb)
    np.testing.assert_allclose(datum.sum(axis=(2, 3)), 1, rtol=0, atol=3e-15)
    counts = np.zeros((6, 6, 3, 3), np.int64)
    for ij in np.ndindex(6, 6):
        v = datum[ij].ravel().clip(0)
        counts[ij] = rng.multinomial(BANK, v / v.sum()).reshape(3, 3)
    return counts, datum


def run():
    rng = np.random.default_rng(190050)
    charts = certify()
    la, ca = instruments(0, 0)
    lb, cb = instruments(1, 1)
    banks_by_arm, probs = zip(
        *(banks(terminal(name), la, lb, rng) for name in ("minus", "plus"))
    )
    frozen = json.loads((HERE / "regional-readout.json").read_text())["rows"][1]
    assert frozen["bookings"] == 4
    reference, plus, minus = np.array(frozen["terminal_counts"])
    reference = reference / reference.sum()
    weights = []
    for c in (ca, cb):
        unit = np.zeros(6)
        unit[0] = 1.0
        weights.append(np.stack([c, unit - c]))
    results = []
    for label, w in (("entropy", -np.log(reference)), ("connected", score(reference))):
        coef = np.einsum("ij,ia,jb->ab", w, *weights)
        coef[0, 0] = 0  # Constant contributions cancel for normalized arms.
        exact = np.sum(coef * (probs[1] - probs[0])[:, :, 1, 1])
        direct_exact = np.sum(w * (words(4, "plus")[1] - words(4, "minus")[1]))
        np.testing.assert_allclose(direct_exact, exact, atol=7e-15, rtol=0)
        predicted = (
            np.sum(coef * (banks_by_arm[1] - banks_by_arm[0])[:, :, 1, 1]) / BANK
        )
        held = np.sum(w * (plus - minus)) / plus.sum()
        # Conditional on the frozen measured reference. Four two-sided bounds:
        # estimated spectra + held detectors, entropy + connected observable.
        factor = math.log(2 * 4 / 0.01)
        err = math.sqrt(factor * np.sum(coef**2) / BANK)
        held_err = np.ptp(w) * math.sqrt(factor / plus.sum())
        assert abs(predicted - held) < err + held_err
        independent = []
        for d in probs:
            p = d[:, :, 1, 1]
            independent.append(np.sum(coef * np.outer(p[:, 0], p[0, :])))
        results.append(
            dict(
                observable=label,
                spectral_prediction=predicted,
                spectral_99=[predicted - err, predicted + err],
                direct_reading=held,
                direct_99=[held - held_err, held + held_err],
                exact_frozen_response=exact,
                unpaired_marginal_forecast=independent[1] - independent[0],
            )
        )
    # An independent complex preparation checks the missing signed lines.
    complex_rows = []
    stock = np.outer(np.array([1, 1j, 0]), np.array([1, -1j, 0])) / 2
    for effect in (la, lb):
        lawplus = np.einsum("soij,ji->so", effect[1:], stock).real
        lawminus = np.einsum("soij,ji->so", effect[1:], np.conjugate(stock)).real
        np.testing.assert_allclose(lawplus, lawminus[:, ::-1], atol=3e-15)
        assert np.max(abs(lawplus - lawminus)) > 0.1
        counts = []
        for arm in (lawplus, lawminus):
            counts.append(
                [
                    rng.multinomial(2**18, p.clip(0) / p.clip(0).sum()).tolist()
                    for p in arm
                ]
            )
        complex_rows.append(counts)
    return dict(
        seed=190050,
        native_triplet_charts=charts,
        certified_ports=len(charts) // 2,
        spectral_settings_per_arm=36,
        copies_per_setting=BANK,
        order=["minus", "plus"],
        population_outputs=["negative", "zero", "positive"],
        line_counts=[v.tolist() for v in banks_by_arm],
        x_detector_coefficients=[ca.tolist(), cb.tolist()],
        complex_plant_signed_counts=complex_rows,
        real_material_signed_generator_means=[0, 0],
        four_booking_results=results,
    )


if __name__ == "__main__":
    result("native-spectra", run())
