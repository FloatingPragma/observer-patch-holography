"""Separate mutual work from a visibility slope on Reciprocal Seam.

The first panel uses all strict births on the enrolled Level 1 sphere. The
second uses a regular continuation of an independently measured Level 202
transfer. Infinite continuations are analytic comparisons, not archive data.
"""

import argparse
import json
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from scipy.special import roots_legendre

from ....electric import SHARP_STOCKS, repair_terms
from ...receipts import matches
from ...row_29.forced_step.forced_step import archive, sphere_chart, SEED
from ...row_29.screen_field import (
    AXES,
    APERTURE_SHA256,
    camera_charts,
    local_transfer,
    neutral_range,
)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
H, KAPPA = 1 / 3, 18
BITS = np.array(list(product((0, 1), repeat=2)))
AXIS = dict(
    X=np.array([[0, 1], [1, 0]]), Q=np.array([[0, 1j], [-1j, 0]]), Z=np.diag([1, -1])
)


def read_pairs():
    manifest = (RUNS / "manifest.json").read_bytes()
    data = json.loads(manifest)
    assert data["release"] == "20261203-electric-seams-v1"
    record = next(r for r in data["runs"] if r["level"] == 1 and r["seed"] == SEED)
    graph, reverse, enrolled = archive(1)  # Checks the archive digest.
    chart = sphere_chart("Level 1", "archived enrollment", graph, reverse, enrolled)
    with np.load(RUNS / record["archive"], allow_pickle=False) as f:
        rows = f["primary_rows"]
    C = np.zeros((len(chart.seams), chart.faces), int)
    strict, signs = [], []
    for s, (a, b) in enumerate(chart.seams):
        for face, sign in chart.sides[s]:
            C[s, face] += sign
        (slot,) = np.flatnonzero(graph[a] == b)
        first, second = int(rows[a, 4 + slot]), int(rows[b, 4 + reverse[a, slot]])
        assert first >> 4 == second >> 4
        if first >> 4 != 1:
            continue
        assert first & 3 == (second >> 2) & 3 and second & 3 == (first >> 2) & 3
        terms = repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3])
        (kick,) = set(t.flux for t in terms) - {0}
        assert abs(kick) == 3 and 2 * sum(t.amplitude**2 for t in terms if t.flux) == 1
        strict.append(s)
        signs.append(kick)
    assert len(strict) == 3 and C.shape == (105, 27)
    for left, right in ((6, 0), (0, 6)):
        terms = repair_terms(left, right)
        assert {t.flux for t in terms} == {0, 3 if left else -3}
        assert 2 * sum(t.amplitude**2 for t in terms if t.flux) == 1
    owners = [chart.seams[s] for s in strict]
    graph = nx.Graph(chart.seams)
    horizons = [min(nx.eccentricity(graph, v=a) for a in pair) for pair in owners]
    meta = dict(
        release=data["release"],
        manifest_sha256=sha256(manifest).hexdigest(),
        archive_sha256=record["archive_sha256"],
        pairs=owners,
        shifts=signs,
        common_productive_records=min(horizons),
    )
    d = np.zeros((len(C), len(strict)))
    d[strict] = np.diag(signs)
    return meta, C, np.array(chart.areas, float), d


def panels(C, areas, d, ticks):
    """Reconstruct electric work by local stepping and distinguish the vacuum overlap."""
    K = C / np.sqrt(areas)
    spectra, vectors = np.linalg.eigh(K.T @ K)
    assert abs(spectra[0]) < 1e-12 and spectra[1] > 1e-9 and spectra[-1] <= 9 + 1e-10
    w, U = spectra[1:], vectors[:, 1:]
    c = U.T @ K.T @ d
    om = np.sqrt(w * (1 - w / 36))
    a = 2 * np.arcsin(np.sqrt(w) / 6)
    f = c / np.sqrt(2 * KAPPA * w * om)[:, None]
    radiative = c.T @ (c / w[:, None])
    coulomb = (d.T @ d - radiative) * H / KAPPA
    # Independent observer-side test. Integrate the electric field actually
    # seen at the three seams. Reconstruct dephasing by the displacement
    # of each oscillator relative to the unstepped copy (Weyl overlap).
    e = d.copy()
    phi = np.zeros_like(c)
    dx = np.zeros_like(c)
    measured = np.zeros((len(c[0]), len(c[0])))
    result = []
    for n in range(1, ticks + 1):
        measured += d.T @ e * H / KAPPA
        phi -= H * (U.T @ (K.T @ e))
        dx += H * phi
        e += H * K @ (U @ phi)
        velocity = phi - H * w[:, None] * dx / 2
        gram = (dx.T @ (om[:, None] * dx) + velocity.T @ (velocity / om[:, None])) / (
            4 * KAPPA
        )
        mode_gram = f.T @ ((1 - np.cos(a * n))[:, None] * f)
        phase = n * coulomb + 2 * f.T @ (np.sin(a * n)[:, None] * f)
        assert np.max(abs(gram - mode_gram)) < 1e-12
        assert np.max(abs(phase - measured)) < 1e-12
        result.append((gram, measured.copy()))
    return result, coulomb


def exact_work(C, areas, d, rates, effects):
    """Gauge-fix one face, check the separated static and early work exactly."""
    matrix = sp.Matrix(C)
    basis = matrix[:, :-1]
    kick = sp.Matrix(d.astype(int))
    cyc = basis * (basis.T * basis).inv() * basis.T * kick
    assert matrix.T * (kick - cyc) == sp.zeros(matrix.cols, kick.cols)
    static = kick.T * (kick - cyc) / (3 * KAPPA)
    assert np.max(abs(np.array(static, float) - rates)) < 1e-12
    e = kick
    phi = sp.zeros(matrix.cols, kick.cols)
    inv_area = sp.diag(*[sp.Rational(6, int(round(6 * a))) for a in areas])
    pairs = list(combinations(range(kick.cols), 2))
    onset = {}
    for n, (_, phase) in enumerate(effects, 1):
        increment = kick.T * e / (3 * KAPPA)
        previous = effects[n - 2][1] if n > 1 else np.zeros_like(phase)
        assert np.max(abs(np.array(increment, float) - (phase - previous))) < 1e-12
        for i, j in pairs:
            if increment[i, j] and (i, j) not in onset:
                onset[i, j] = (n, str(increment[i, j]))
        phi -= matrix.T * e / 3
        e += matrix * inv_area * phi / 3
    return static, onset


def pointers(g, p):
    """Joint logical echo readings of two bays, with the third bay's word known."""
    delta = BITS[:, None, :] - BITS[None, :, :]
    attenuation = np.einsum("ijk,kl,ijl->ij", delta, g, delta)
    angle = np.einsum("ij,jk,ik->i", BITS, p, BITS) / 2
    rho = np.exp(-attenuation + 1j * (angle[None, :] - angle[:, None])) / 4
    assert np.linalg.eigvalsh(rho).min() > -1e-12
    tables = {}
    for x, y in product("XQZ", repeat=2):
        row = []
        for i, j in product((1, -1), repeat=2):
            joint = np.kron(np.eye(2) + i * AXIS[x], np.eye(2) + j * AXIS[y])
            row.append(float(np.trace(joint @ rho).real / 4))
        assert min(row) >= -1e-12 and abs(sum(row) - 1) < 1e-12
        tables[x + y] = np.array(row).reshape(2, 2)
    return tables


def recover(tables):
    v = np.array([1, -1])

    def correl(name):
        return v @ tables[name] @ v

    real = correl("XX") + 1j * correl("QX")
    quad = correl("XQ") + 1j * correl("QQ")
    cross = np.log(abs(real - 1j * quad) / abs(real + 1j * quad)) / 4
    z = v @ (tables["XZ"] + 1j * tables["QZ"])
    mutual = np.angle(z[1] / z[0])
    return cross, mutual


def marginals(tables):
    return np.array([[t.sum(axis=1), t.sum(axis=0)] for t in tables.values()])


def test_pointers(meta, C, areas, d):
    ticks = meta["common_productive_records"]
    effects, rates = panels(C, areas, d, ticks)
    static, onset = exact_work(C, areas, d, rates, effects)
    output = []
    for i, j in combinations(range(3), 2):
        (k,) = {0, 1, 2} - {i, j}
        arm = np.ix_([i, j], [i, j])
        observed = []
        for n, (gram, phase) in enumerate(effects, 1):
            g, p = gram[arm], phase[arm]
            # Read the spectator in the word basis. Use both subensembles.
            for bit in (0, 1):
                angles = p + np.diag(2 * bit * phase[[i, j], k])
                t = pointers(g, angles)
                cross, mutual = recover(t)
                assert abs(cross - g[0, 1]) < 1e-12
                assert abs(np.exp(1j * mutual) - np.exp(1j * p[0, 1])) < 1e-12
                independent = pointers(np.diag(g.diagonal()), angles)
                assert np.max(abs(marginals(independent) - marginals(t))) < 1e-12
                assert abs(recover(independent)[0]) < 1e-12
                # Muting work and reversing the second physical kick separately.
                assert abs(recover(pointers(g, np.diag(angles.diagonal())))[1]) < 1e-12
                sign = np.array([[1, -1], [-1, 1]])
                assert (
                    np.max(
                        abs(
                            np.array(recover(pointers(g * sign, angles * sign)))
                            + [cross, mutual]
                        )
                    )
                    < 1e-12
                )
            observed.append([n, round(float(cross), 10), round(float(mutual), 10)])
        output.append(
            dict(
                pair_indices=[i, j],
                secular_phase_per_tick=str(static[i, j]),
                first_work_tick_and_phase=onset[i, j],
                tick_cross_visibility_mutual_phase=observed,
            )
        )
    return output


def quadrature(order, shifts, charge, axes):
    """Duffy triangles from the integrable singularity at zero to four edges.

    Integrate the three oriented terms individually before adding them.
    Opposite triangles are equal. The radial and tangential integrations
    are both Gauss–Legendre. Work is also resolved by orientation.
    """
    x, weight = roots_legendre(order)
    u = (x[:, None] + 1) * np.pi / 2
    v = u * x[None, :]
    wgt = u * weight[:, None] * weight[None, :] / (4 * np.pi)
    result = np.zeros((len(shifts), len(axes), 2))
    for kx, ky in ((u, v), (v, u)):
        waves = np.array([4 * np.sin((a * kx + b * ky) / 2) ** 2 for a, b in axes])
        w = waves.sum(axis=0)
        om = np.sqrt(w * (1 - w / 36))
        fraction = waves / w
        visibility = fraction * wgt * charge**2 / (2 * KAPPA * om)
        rate = (1 - fraction) * wgt * H * charge**2 / KAPPA
        for j, r in enumerate(shifts):
            wave = np.cos(kx * r)
            result[j, :, 0] += (visibility * wave).sum(axis=(1, 2))
            result[j, :, 1] += (rate * wave).sum(axis=(1, 2))
    return result


def regular():
    camera, charts = camera_charts()
    stencil = local_transfer(charts["archived_enrollment"])
    rows = np.array(stencil["signed_transfer_rows"])
    (charge,) = set(rows[:3, 0])
    assert np.array_equal(
        (rows[:3] ** 2).sum(axis=0), charge**2 * np.array([3, 1, 1, 0, 0, 0, 1])
    )
    axes = np.array(AXES)
    _, covariance, _ = neutral_range()
    assert np.array_equal(axes.T @ axes, 4.5 * np.asarray(covariance.tolist(), float))
    # The shifts specify triangle translations along one measured axis.
    radii = [2, 4, 8, 16, 32, 64, 128]
    shifts = sorted({i for r in radii for i in (r, r + 1)})
    coarse, fine = (quadrature(n, shifts, charge, axes) for n in (256, 320))
    assert np.max(abs(coarse - fine)) < 1e-10
    assert np.max(abs(fine[:, :, 1].sum(axis=1))) < 1e-11
    assert np.max(abs(fine[0, :, 1])) > 1e-3
    predicted = charge**2 / (4 * np.pi * KAPPA * np.sqrt(2))
    comparisons = []
    for r in radii:
        a, b = fine[shifts.index(r)], fine[shifts.index(r + 1)]
        slope = (a[:, 0] - b[:, 0]).sum()
        comparisons.append(
            dict(
                face_steps=r,
                visibility=round(float(a[:, 0].sum()), 11),
                decrement=round(float(slope), 12),
                scaled=round(float(slope * r * (r + 1)), 7),
                work_phase_by_orientation=[round(float(t), 11) for t in a[:, 1]],
            )
        )
    return dict(
        camera_manifest=camera["manifest_sha256"],
        aperture=APERTURE_SHA256,
        measured_stencil=stencil,
        asymptotic_normalization=round(float(predicted), 9),
        continued_lattice=comparisons,
    )


def result():
    meta, C, areas, d = read_pairs()
    finite = test_pointers(meta, C, areas, d)
    return dict(sphere=meta, finite_comparisons=finite, regular_screen=regular())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = result()
    if args.verify:
        if not matches(HERE / "readings.json", record):
            raise ValueError("Changed readings")
        print(
            "Verified all strict echo pairs and the independent regular-screen continuation."
        )
    else:
        print(json.dumps(record, indent=2))
