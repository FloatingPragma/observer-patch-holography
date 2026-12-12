"""All outcomes of the three strict returns, with one ending one record later."""

from argparse import ArgumentParser
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from ...row_04.equal_visit import acquire
from ..price_spectrum.coverage import calibrate
from ..price_spectrum.design import HOLD, PAIRS, WAITS

HERE = Path(__file__).resolve().parent
UNIT = 10**13
WORDS = np.array(list(product((0, 1), repeat=3)))
PAIRS_I = list(combinations(range(3), 2))
TWO = np.array(list(product((0, 1), repeat=2)))
WALSH = (-1) ** (TWO @ TWO.T)
SETTINGS = WAITS + HOLD


def geometry(mounted=False):
    acquire.check_operations()
    t, c, a, d, strict, digest = acquire.chart(1, mounted)
    assert tuple(strict) == PAIRS and all(i == 1 for i in strict.values())
    C, D = c.toarray(), d.toarray()
    K = C / np.sqrt(a)
    k, V = np.linalg.eigh(K.T @ K)
    assert abs(k[0]) < 1e-11 and k[1] > 1 and k[-1] < 9
    k = k[1:]
    r = (K @ V[:, 1:]) / np.sqrt(k)
    idx = [t.seams.index(e) for e in PAIRS]
    # Colour bank of charged_edge at its reference 56.
    q = np.zeros(80)
    q[[1, 10, 25]] = -3
    q[[0, 2, 4, 5, 6, 7, 8, 9, 56]] = 1
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    assert np.linalg.norm(D @ e - q) < 1e-11 and np.linalg.norm(C.T @ e) < 1e-11
    x = r[idx]
    return (np.arccos(1 - k / 18), x, e[idx]), digest


def evolution(geo, n, later=(2,), plant=False):
    """Relative branch phases and displacements after actual link erasures."""
    phi, x, e = geo
    P = np.eye(3) - x @ x.T
    scale = 2 * (1 - np.cos(phi))
    gain = 1 + scale / (1 + scale) if plant else np.ones(len(phi))
    alpha = x * np.sqrt(gain / (12 * np.sin(phi)))
    z = np.zeros((8, len(phi)), complex)
    action = np.zeros(8)
    for age, seats in [(n, (0, 1, 2)), (1, later)]:
        bits = WORDS * np.isin(range(3), seats)
        rot = np.exp(-1j * age * phi)
        amp = bits @ alpha
        jump = amp * (rot - 1)
        z *= rot
        action -= age * np.sum(bits * (bits @ P + 2 * e / 3), axis=1) / 12
        action += (amp**2) @ rot.imag + np.sum((z.conj() * jump).imag, axis=1)
        z += jump
    return action, z


def readings(history, nuisance=False):
    """Terminal signs. The nuisance arm adds a non-Gaussian packet and phases."""
    action, displacement = history
    if nuisance:
        a, b, c = WORDS.T
        action = action + 1.9 * a * b - 0.8 * b * c + 2.1 * a * b * c
    out = []
    for i in range(3):
        left = WORDS[:, i] == 0
        right = ~left
        x, y = displacement[left], displacement[right]
        delta = y - x
        phase = action[right] - action[left] + (x.conj() * y).imag.sum(axis=1)
        z = np.exp(1j * phase - 0.5 * np.sum(abs(delta) ** 2, axis=1))
        if nuisance:
            # One quantum in the normalized combination of all 26 lines,
            # with a common coherent offset on the first output line.
            z *= (1 - abs(delta.sum(axis=1)) ** 2 / delta.shape[1]) * np.exp(
                4j * delta[:, 0].imag
            )
        signed = WALSH @ z / 4
        out.append(np.stack([signed.real, signed.imag], axis=-1))
    return np.rint(UNIT * np.array(out)).astype(np.int64).tolist()


def extract(signed):
    raw = np.asarray(signed) / UNIT
    complex_sign = raw[..., 0] + 1j * raw[..., 1]
    z = complex_sign @ WALSH
    out = []
    for i, j in PAIRS_I:
        cross = []
        for x, y in [(i, j), (j, i)]:
            b = [t for t in range(3) if x != t].index(y)
            # Every term counts. Keep the remaining sign matched across
            # products so that even a three-word phase drops out.
            cross.append(z[x, TWO[:, b] == 1] * z[x, TWO[:, b] == 0].conj())
        product_sum = np.sum(cross[0] * cross[1].conj())
        out.append(np.angle(product_sum) if product_sum else np.nan)
    return np.array(out), float(min(abs(z).flat))


def pulse(geo, waits):
    phi, x, _ = geo
    theta = np.outer(waits, phi)
    response = np.cos(theta) - np.sin(theta) * np.tan(phi / 2) - 1
    weights = np.array([x[i] * x[j] for i, j in PAIRS_I])
    return response @ weights.T / 6


def witness(signed):
    # Inclusive correlations at n = 6. Every flag, word, and outcome counts.
    phase, _ = extract(signed)
    visibility = np.linalg.norm(np.asarray(signed) / UNIT, axis=(1, 2))
    ceilings = 1 / np.sqrt(1 + abs(np.sin(phase / 2)))
    assert min(visibility[1:]) < ceilings[-1] < 0.995565
    shots = 150_000_000
    eps = np.sqrt(2 * np.log(4800) / shots)
    error = 4 * np.arcsin(4 * np.sqrt(2) * eps / 0.9)
    assert min(visibility) > 0.9 + 8 * np.sqrt(2) * eps
    assert 2 * error < abs(phase[-1]) and error < 0.00846
    return dict(
        visibility=visibility.round(8).tolist(),
        smaller_BC_visibility_upper=0.995565,
        trials_per_basis=shots,
        single_appointment_angle_error_upper=0.00846,
    )


def recover(geo, signed):
    """Each crossed pair determines one offset and both quadratures per line."""
    phi, x, _ = geo
    angles = np.array([extract(t)[0] for t in signed])
    theta = np.outer(SETTINGS, phi)
    basis = np.c_[np.ones(len(theta)), np.cos(theta), np.sin(theta)]
    inv = np.linalg.inv(basis[:53])
    params = inv @ angles[:53, 1:]
    weight = (x[:2] * x[2]).T * (1 + 1j * np.tan(phi[:, None] / 2)) / 6
    gains = (params[1:27] - 1j * params[27:]) / weight
    held_err = np.max(abs(basis[53:] @ params - angles[53:, 1:]))
    # Per signed expectation tolerance 1e-10. For |z| > .90, each
    # direction uses four phasors reconstructed from four complex signs.
    angular = 4 * np.arcsin(4 * np.sqrt(2) * 1e-10 / 0.90)
    uncertainty = 2 * angular * np.linalg.norm(inv, np.inf) / np.min(abs(weight))
    return angles, gains, float(held_err), float(uncertainty)


def compute(mounted=False):
    geo, digest = geometry(mounted)
    _, _, _, rank = calibrate()
    phi = geo[0]
    target = pulse(geo, SETTINGS)
    regular = [evolution(geo, n) for n in SETTINGS]
    actual = [readings(h) for h in regular]
    noise = [readings(h, True) for h in regular]
    planted = [readings(evolution(geo, n, plant=True)) for n in SETTINGS]
    angles, gains, err, bound = recover(geo, actual)
    changed, ng, _, _ = recover(geo, noise)
    _, pg, _, _ = recover(geo, planted)
    freq = 2 * (1 - np.cos(phi))
    design = 1 + freq / (1 + freq)
    assert np.max(abs(angles[:, 0])) < 1e-11
    assert np.max(abs(angles[:, 1:] - target[:, 1:])) < 1e-11
    assert np.max(abs(angles - changed)) < 1e-11
    assert np.max(abs(pg - design[:, None])) < 1e-6
    assert np.max(abs(gains - 1)) < 1e-6 and np.max(abs(ng - 1)) < 1e-6
    assert err < 1e-10
    floor = min(extract(row)[1] for row in actual + noise + planted)
    assert floor > 0.90 and bound < 0.01
    # At n=6 and 7, both crossed pairs have held settings. Move only
    # the terminal instruments. Changing the order reverses the sign.
    controls = []
    for n in (6, 7):
        for later in ((), (2,), (0, 1)):
            raw = readings(evolution(geo, n, later))
            y, _ = extract(raw)
            sign = 0 if not later else 1 if later == (2,) else -1
            assert np.max(abs(y - sign * angles[SETTINGS.index(n)])) < 1e-11
            controls.append(
                dict(n=n, later=list(later), signs=raw, angle=y.round(10).tolist())
            )
    marker = np.array(actual[SETTINGS.index(6)])
    marker[2] = 0
    blind, floor_mark = extract(marker)
    assert floor_mark == 0 and np.isnan(blind[1:]).all()
    return dict(
        release=acquire.native.RELEASE,
        seed=2026120113,
        level=1,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        contacts=[list(x) for x in PAIRS],
        rank=rank,
        unit=UNIT,
        fitted=list(WAITS),
        held=list(HOLD),
        signed=actual,
        controls=controls,
        alternate_six=dict(
            noise=noise[SETTINGS.index(6)], plant=planted[SETTINGS.index(6)]
        ),
        visibility_floor=float(np.floor(floor * 1e8) / 1e8),
        contrast_six=witness(actual[SETTINGS.index(6)]),
        measured_angle_six=angles[SETTINGS.index(6)].round(10).tolist(),
        predicted_angle_six=target[SETTINGS.index(6), 1:].round(10).tolist(),
        maximum_holdout_error_below=1e-10,
        all_line_error_below=1e-6,
        gain_error_if_sign_error_1e_10=float(np.ceil(bound * 1e6) / 1e6),
        line_columns=[
            "radians",
            "AC",
            "BC",
            "AC_noise",
            "BC_noise",
            "AC_plant",
            "BC_plant",
        ],
        lines=np.column_stack([phi, gains.real, ng.real, pg.real]).round(8).tolist(),
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--archive", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    path = HERE / "result.json"
    result = compute(args.archive)
    if args.write:
        path.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    assert json.loads(path.read_text()) == result
    print("Replayed all terminal signs, crossed phases and 52 gains.")
