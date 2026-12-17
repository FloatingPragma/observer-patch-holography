"""Rebuild the complete contrast map, including both detectors and all misses."""

from functools import cache
from itertools import product
from math import sqrt
from re import findall

import numpy as np
import sympy as sy

from . import focus_motion as motion
from . import focus_reading as read
from . import focus_source as src
from . import joined_range as r
from . import ruler_source
from .registration import HERE, digest
from .test_motion import same, saved

LAYERS = (("BC", "GI"), ("BF", "CD"), ("AB", "DE"), ("DG",), ("GH",))
ID = src.ROWS


@cache
def gate(start, end):
    # Gaussian dyadic arithmetic is exact for these short paths.
    m = np.eye(9, dtype=complex)
    for t in range(start, end):
        for e in LAYERS[t % 5]:
            i, j = map(r.NAMES.index, e)
            u = (m[i] + m[j]) / 2
            v = (m[i] - m[j]) * 1j / 2
            m[i], m[j] = u - v, u + v
    assert np.array_equal(m @ m.conj().T, np.eye(9))
    return m


def transition(cut):
    return gate(cut, 11)[2, :, None] * gate(1, cut)[:, ID]


def test_exact_response_and_calibration():
    pilot = saved("focus_calibration")
    prior = ruler_source.read()
    assert pilot["registration_sha256"] == digest(ruler_source.FILE)
    assert prior["manifest_sha256"] == pilot["manifest_sha256"]
    assert list(pilot["holders"].values()) == prior["names"]
    assert saved("end_map")["layers"] == [list(q) for q in LAYERS]
    assert src.SITES == "ABCDF"
    before, after = map(transition, [1, 6])
    for x in (before, after):
        assert not x[[4, 6, 7, 8]].any()
        assert np.array_equal(x.sum(axis=0), gate(1, 11)[2, ID])
    a = gate(1, 11)[2, 0].conjugate()
    z = a * np.vstack((before[ID], after[ID[1:]], -1j * before.sum(axis=0)))
    matrix = np.hstack((z.real, -z.imag))
    assert np.array_equal(matrix, src.measure()[0])
    K = sy.Matrix((matrix * 64).astype(int).tolist())
    assert K.det() == 2**15 * 13**6
    assert np.array_equal(matrix * 64, saved("focus_program")["matrix_times_64"])
    # Bind the real matrix and the integer right inverse used in Lean.
    text = (HERE / "FocusRange.lean").read_text().split("theorem responseOnto")[1]
    for letter, rows in (
        ("x", text.split("∃")[1].split(":=")[0].splitlines()[1:]),
        ("y", text.split("refine ⟨")[1].splitlines()[1:11]),
    ):
        num = np.zeros((10, 10), int)
        for i, row in enumerate(rows):
            for sign, value, index in findall(
                r"([+-]?)([0-9]*)\*?" + letter + r"([0-9])", row.split("=")[0]
            ):
                num[i, int(index)] = int(value or 1) * (-1 if sign == "-" else 1)
        if letter == "x":
            assert np.array_equal(num, np.array(K.tolist(), int))
        else:
            assert sy.Matrix(num.tolist()) * K == 5408 * sy.eye(10)


def launches():
    p = saved("focus_program")
    arr = np.array(p["launches"]) / p["scale"]
    y = arr[:, 0] + 1j * arr[:, 1]
    return y / np.linalg.norm(y, axis=1)[:, None]


def test_points_and_stored_precision():
    # Exact coefficient arithmetic on the nine-station distance table.
    table = saved("joined_forecast")["surveys"]["ACEFG"]["centred_at_B"]
    q = sy.sqrt(5) / 5
    gram = (1 + q) * sy.eye(3) - q * sy.ones(3)
    a = sy.Matrix([table[i] for i in ID])
    norms = (a * gram * a.T).diagonal()
    P = sy.ones(5, 1).row_join(a).row_join(norms.T)
    assert P.det() != 0
    assert all(
        P.extract(rows, range(5)).rank() == 4
        for rows in [[j for j in range(5) if j != i] for i in range(5)]
    )
    d = sy.ones(5, 1) * norms + norms.T * sy.ones(1, 5) - 2 * a * gram * a.T
    assert (d - sy.Matrix(src.matrix()[np.ix_(ID, ID)])).evalf().norm() < 1e-12
    exact = []
    for n, v in enumerate(src.PATTERNS):
        direction = sy.Matrix([v[0], -sum(v), *v[1:]])
        l = sy.simplify(-2 * (d * direction)[1] / direction.dot(d * direction))
        w = sy.eye(5)[:, 1] + l * direction
        assert sy.simplify(w.dot(d * w)) == 0
        if n == 1:
            assert sy.simplify(l - 5 / (21 - 4 * q)) == 0
            assert float(l) > 0.26 and float(l) < 0.27
            assert all(
                not float(l * (4 * x + 2 * y - z)) in (0.0, 1.0)
                for x, y, z in list(product([0, 1], repeat=3))[1:]
            )
        exact.append(w)
    a0 = sy.Matrix(saved("focus_program")["matrix_times_64"]).inv() * 64
    for (j, k), observed in zip(src.CASES, launches()[:7], strict=True):
        target = a0 * sy.Matrix([*exact[j], *exact[k][1:], 0])
        z = np.array(target.evalf(30), float).ravel()
        u = z[:5] + 1j * z[5:]
        assert np.linalg.norm(u / np.linalg.norm(u) - observed) < 8e-13
        for cut, n in zip([1, 6], [j, k], strict=True):
            y = transition(cut) @ observed
            measured = (y / y.sum()).real
            assert abs(measured[ID] - np.array(exact[n], float).ravel()).max() < 1e-11


def test_all_trial_signs():
    raw = saved("focus_signs")
    checks = saved("focus_checks")
    plan = saved("focus_forecast")
    data = launches()
    d = src.matrix()
    assert checks["forecast_sha256"] == motion.PIN == digest(read.PLAN)
    assert raw["program_sha256"] == digest(src.PROGRAM)
    # Infer the local sign expectation from the unmasked site amplitudes,
    # keeping every site, including the sites away from the five sources.
    y = [transition(cut) @ z for z in data for cut in src.CUTS]
    gain = abs(np.sum(y, axis=1)) ** 2
    assert np.min(gain) > 0.057
    w = np.real(np.asarray(y) / np.sum(y, axis=1)[:, None])
    parity = np.array([1 if i in "ACEFG" else -1 for i in r.NAMES])
    for k, det in enumerate("CD"):
        ref = gain / (1 + k)
        lines = [v for row in raw["panels"][det] for v in row]
        obs = checks["controls"][det]
        for t, line in enumerate(lines):
            assert set(line.keys()) == set("*" + src.ANCHORS[det])
            unused = checks["other"][det][t]
            assert set(unused).isdisjoint(line)
            assert abs(read.signed(line["*"]) - ref[t]) < read.EPS
            mean = w[t] @ d
            for i, l in enumerate(r.NAMES):
                z = read.signed({**line, **unused}[l])
                assert abs(z - ref[t] * (1 - mean[i] / 8)) < read.EPS
            assert (
                abs(read.signed(obs["planes"][t]) - ref[t] * (w[t] @ parity)) < read.EPS
            )
        ctrl = obs["scrambled_first_moving"]
        pop = abs(y[2]) ** 2 / (1 + k)
        for i, l in enumerate(r.NAMES):
            assert abs(read.signed(ctrl[l]) - pop @ (1 - d[:, i] / 8)) < read.EPS
        assert abs(read.signed(ctrl["*"]) - pop.sum()) < read.EPS
        assert abs(read.signed(ctrl["planes"]) - pop @ parity) < read.EPS
    mat = w @ d @ w.T
    for (i, j), v in zip(read.PAIRS, checks["pair_products"], strict=True):
        assert (
            abs(read.signed(v, 2**51) - gain[i] * gain[j] * (1 - mat[i, j] / 8) / 10)
            < motion.PAIR_ERROR
        )
    # Test the actual probabilities, independently of both reconstructions.
    p = np.stack([abs(data @ gate(1, t)[:, ID].T) ** 2 for t in plan["stops"]], axis=1)
    assert np.max(abs(np.array(checks["sightings"]) / 2**29 - p)) < motion.SITE_ERROR
    assert (
        np.max(
            abs(
                np.array(plan["listeners"]["D"]["predicted_sightings"]) / read.SCALE - p
            )
        )
        < 0.00023
    )
    assert abs(mat[2, 2]) < 1e-11 and mat[14, 14] > 0.098
    assert all(np.isclose(w[i].sum(), 1) for i in range(16))


def test_actual_range_and_ambiguities():
    # The same station metric and height normal are used throughout.
    d = src.matrix()
    x = np.array(saved("joined_report")["surveys"]["ACEFG"]["positions"])
    normal = x[[0, 2, 5]].sum(axis=0) / (1 - 2 * r.Q)
    assert np.allclose(x @ normal, [1, 0, 1, 0, 1, 1, 1, 0, 0])
    # A localized start and unphased end give rational contrasts.
    # The level can leave [0,1] while failing the single point reading.
    z = gate(12, 18)[4] * gate(4, 12)[:, 6]
    w = (z / z.sum()).real
    assert np.isclose((w @ x) @ normal, 1.5)
    assert np.isclose(
        w @ d @ w / 2, w @ (x * x).sum(axis=1) - np.linalg.norm(w @ x) ** 2
    )
    assert np.isclose(sum(w[i] for i in [0, 2, 4, 5, 6]), 1.5)
    assert 0.0025 < abs(w @ d @ w / 2) < 0.0026
    # Projecting onto just two planes is impossible for the measured
    # point even when either team uses its full error allowance.
    out = motion.run()
    same(out, saved("focus_report"))
    for panel in out["readers"].values():
        assert panel["control"]["minimum_binary_gap"] > 0.04
        assert panel["control"]["assignment_error"] < 0.01
        assert panel["least_endpoint_singular"] > 0.1787
        assert panel["perturbation_limit"] < 0.0127
        assert panel["five_other_stations"]["max_point_difference"] < 0.000078
        assert panel["sighting_max_difference"] < 0.000217
    assert (
        max(o["point_only"] for o in out["paired"]["max_differences"].values())
        < 0.00102
    )
    assert out["largest_differences"]["common_positions"] < 0.000060
    assert out["largest_differences"]["common_velocities"] < 0.000028
    assert sqrt(3 / 0.10557) * 0.00182 < 0.010


def test_pinned_and_recomputed_forecasts():
    # Readers can reproduce the forecast with no access to launch files.
    new = read.freeze()
    saved_plan = saved("focus_forecast")
    for det in "CD":
        a = new["listeners"][det]
        b = saved_plan["listeners"][det]
        assert (
            abs(
                np.array(a.pop("predicted_sightings")) - b.pop("predicted_sightings")
            ).max()
            <= 1
        )
    new["pair_indices"] = [list(z) for z in new["pair_indices"]]
    same(new, saved_plan)
    stored = saved("focus_program")
    recomputed = src.make()
    assert abs(np.array(stored.pop("launches")) - recomputed.pop("launches")).max() <= 1
    same(stored, recomputed)


def test_resolvable_ball_on_the_original_gates():
    """Check all ordered pairs on the test grid by the coherent transfers.
    This is an independent calculation of exact trial means to roundoff."""
    from . import focus_volume

    same(focus_volume.run(), saved("focus_volume"))
    d = src.matrix()
    stations = read.joint.points(d, "BACF", d)
    normal = stations[[0, 2, 5]].sum(axis=0) / (1 - 2 * r.Q)
    centre = (5 / (21 - 4 * r.Q)) * (4 * stations[0] + 2 * stations[2] - stations[5])
    grid = centre + np.array(list(product(range(-2, 3), repeat=3))) * 0.01
    assert len(grid) == 125 and min(grid @ normal) > 1
    s = ((grid[:, None] - stations) ** 2).sum(axis=2)
    # Invert actual distances, independently of the derivative calculation.
    coeff = np.linalg.solve(d[np.ix_(ID, ID)], s[:, ID].T).T
    assert np.max(abs(coeff.sum(axis=1) - 1)) < 1e-12
    i, j = np.indices((125, 125)).reshape(2, -1)
    rows = np.column_stack((coeff[i], coeff[j, 1:], np.zeros(len(i))))
    y = np.linalg.solve(src.measure()[0], rows.T).T
    assert max(np.linalg.norm(y, axis=1)) < 9.206
    y = np.rint(2**42 * y / np.linalg.norm(y, axis=1)[:, None])
    psi = y[:, :5] + 1j * y[:, 5:]
    psi /= np.linalg.norm(psi, axis=1)[:, None]
    for t, index in [(1, i), (6, j)]:
        a = psi @ transition(t).T
        g = a.sum(axis=1)
        assert (abs(g) ** 2 / 2).min() > 0.014
        via = (a / g[:, None]).real @ d
        assert abs(via - s[index]).max() < 2e-9
        for anchors in src.ANCHORS.values():
            x = read.joint.points(d, anchors, d)
            u, v = read.joint.align(x, stations)
            reconstructed = read.joint.points(d, anchors, via) @ u + v
            assert abs(reconstructed - grid[index]).max() < 2e-9
