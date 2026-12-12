"""Independent full columns, arbitrary fluxes, and an injected price slope."""

from collections import Counter
from itertools import pairwise
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile.balanced import (
    receiver as r,
)


def key(word):
    return tuple(sorted(word.items()))


def columns(words, angles):
    landings = {key(x): i for i, x in enumerate(words)}
    data = []
    for i, word in enumerate(words):
        edges = {tuple(sorted((x, y))) for x in word for y in r.m.paths.k.neighbours(x)}
        for edge in sorted(edges):
            x, y = edge
            a, b = word.get(x, 4), word.get(y, 4)
            if a == b:
                continue
            out = r.m.paths.swap_term(a, b)
            after = word.copy()
            after.update({x: out.left, y: out.right})
            after = {u: t for u, t in after.items() if t != 4}
            j = landings.setdefault(key(after), len(landings))
            data.extend(
                [
                    (i, i, 0.5),
                    (j, i, -0.5 * np.exp(1j * angles.get(edge, 0) * out.flux)),
                ]
            )
    h = np.zeros((len(landings), 9), complex)
    for i, j, c in data:
        h[i, j] += c
    x = np.array([sum(r.m.paths.k.axial(z) for z, t in end) / 4 for end in landings])
    assert len(x) > 60
    np.testing.assert_array_equal(np.diff(x[:9]), [1 / 8] * 8)
    return h, x - x[0]


def expectation(matrix, psi):
    # Farther matrix elements must vanish before applying any visibility.
    eye = np.arange(len(psi))
    np.testing.assert_allclose(matrix[abs(eye[:, None] - eye) > 1], 0, atol=3e-15)
    near = np.diag(matrix, 1) * psi[:-1].conj() * psi[1:] * r.V ** (r.Q**2)
    return np.diagonal(matrix).real @ abs(psi) ** 2 + 2 * near.real.sum()


def full(angles, potential, kick, choice):
    cal = r.instrument()
    words, currents, _ = r.build(choice)
    h, x = columns(words, angles)
    phase = np.array(
        [sum(angles.get(e, 0) * q for e, q in step.items()) for step in currents]
    )
    psi = np.array(cal["amplitudes"]) * np.exp(1j * (kick * x[:9] + phase))
    h[:9] += np.diag(potential(x[:9]))
    work = expectation(h[:9], psi)
    velocity = expectation(1j * h[:9] * (x[None, :9] - x[:9, None]), psi)
    h[:9] -= 4 * np.eye(9)
    a = 2 * h.conj().T @ (x[:, None] * h) - (h.conj().T @ h) * (
        x[None, :9] + x[:9, None]
    )
    return np.array([work, velocity, expectation(a, psi)])


def test_complete_readings_and_injected_force():
    rng = np.random.default_rng(20261212)
    cal = r.instrument()
    mu = cal["mobility"]
    for i in range(8):
        angles = {
            tuple(map(tuple, e)): v
            for e, v in zip(
                cal["edges"], rng.uniform(-0.4, 0.4, len(cal["edges"])), strict=True
            )
        }
        phase = []
        for face in r.FACES:
            sites = list(map(tuple, r.m.MESH.V + 3 * np.array(face)))
            phase.append(
                sum(
                    (1 if x < y else -1) * angles[tuple(sorted((x, y)))]
                    for x, y in pairwise(sites + sites[:1])
                )
            )
        lval, t = np.cos(phase)
        recoil = mu * (2 * np.cos(3 * phase[0]) + 2 * lval + 4 * t) / 8
        for slope in (0.0, 0.03, -0.03):

            def price(x):
                return slope * x

            both = np.array([full(angles, price, 0, p) for p in r.PROGRAMS])
            np.testing.assert_allclose(*both[:, :2], rtol=0, atol=3e-15)
            np.testing.assert_allclose(
                both[:, 2],
                -slope * recoil + np.array([0, 2.5 * mu * (lval - t)]),
                rtol=0,
                atol=3e-15,
            )
            assert abs(recoil) > 1e-4
        for kick in (-1.3, 0.7, 4):
            a, b = [full(angles, lambda x: 0 * x, kick, p) for p in r.PROGRAMS]
            np.testing.assert_allclose(a[:2], b[:2], rtol=0, atol=3e-15)


def test_inverse_square_injection():
    mu = r.instrument()["mobility"]
    for radius in (48, 64, 96, 128, 160):
        for z in (1.0, -1.0):

            def price(x):
                return -z / (radius + x)

            result = full({}, price, 0, r.PROGRAMS[0])[2]
            np.testing.assert_allclose(
                result, -z * mu / (radius * (radius + 1)), atol=2e-15, rtol=0
            )


def test_common_bias_and_blank_calibration():
    cal = r.instrument()
    bias = Counter()
    for e, t in zip(cal["edges"], cal["bias"], strict=True):
        a, b = map(tuple, e)
        bias[a] += t
        bias[b] -= t
    assert len(bias) == 10 and not any(bias.values())
    assert cal["electric"][0] > 0
    np.testing.assert_allclose(*cal["electric"], rtol=1e-14)
    np.testing.assert_allclose(
        full({}, lambda x: 0 * x, 0, r.PROGRAMS[0]), [cal["opening"], 0, 0], atol=5e-15
    )


def test_paired_stationary_results():
    data = json.loads((r.HERE / "readings.json").read_text())["readings"]
    for key, rows in data.items():
        for radius, v in rows.items():
            y, a = v["acceleration"]
            assert abs(y) < 1e-18 and min(v["recoil"]) > 0.009
            np.testing.assert_allclose(a, v["prediction"], atol=8e-18, rtol=0)
            if key == "0":
                assert 0.95 < v["radial_ratio"] < 1.01
                if int(radius) in r.compare.f.RANGES:
                    assert abs(v["relative_error"]) < 0.1
    for k in data["2"]:
        a, b = data["2"][k], data["-2"][k]
        assert a["acceleration"][1] < 0 < b["acceleration"][1]
        if "bearing" in a:
            assert a["bearing"] == b["bearing"] < 0 and a["delay"] == b["delay"] > 0


def test_hidden_reflection_and_time():
    # Reflection across the horizontal fixes every optical encounter but
    # reverses the odd angular quadrature. Verify using the plane waves.
    kx, ky = r.modes.modes()[3].transpose(2, 0, 1)
    v = r.modes.angular(kx, 2)
    for x, y in [(0, 0), (1, -1), (42, 0), (128, 0), (128, 1)]:
        minus = ((2 - v) * np.cos(x * kx + y * ky)).mean(axis=1)
        reflected = (v * np.cos((x + y) * kx - y * ky)).mean(axis=1)
        np.testing.assert_allclose(minus, reflected, atol=5e-15)
        if y == 0 or x <= 1:
            np.testing.assert_allclose(
                minus, (v * np.cos(x * kx + y * ky)).mean(axis=1), atol=5e-15
            )
    for h in (-1, 0, 1, 2):
        q = [[96, 1], [97, 0], [128, 1], [129, 0]]
        one = r.modes.features(q, harmonic=h)[0]
        for t in (1, 73, 188):
            last = r.modes.features(q, t=t, harmonic=h)[0]
            np.testing.assert_allclose(one @ one.T, last @ last.T, atol=1e-16, rtol=0)
