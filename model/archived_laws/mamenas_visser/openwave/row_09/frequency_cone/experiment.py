"""Original-start material readouts on the source-matched signed guide bands."""
from functools import cache
import math
import random

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from ...row_02.acquisition import analyzers, mode_frame, projector
from ...row_30.native_record.receiver import losses
from ...row_30.native_record.routing import evolve, route
from ..native_energy_transfer.__main__ import EDGE, branches, references

SETTING = math.sqrt(2)
SHOTS = 2**34
CLOCK_SHOTS = 2**44
AXES = {"X": 1, "Y": -1j}


def counts(rng, probabilities, shots=SHOTS):
    raw = np.asarray(probabilities, dtype=float).ravel()
    if not np.isfinite(raw).all() or raw.min() < -2e-11 or abs(raw.sum() - 1) > 2e-10:
        raise ValueError("incomplete detector")
    # Integer weights prevent platform roundoff at zero from changing the sampler.
    weights = np.rint(np.maximum(raw, 0) * 10**12).astype(np.int64).tolist()
    total = sum(weights)
    left = shots
    result = []
    for weight in weights[:-1]:
        if not weight or not left:
            count = 0
        elif weight == total:
            count = left
        else:
            count = rng.binomialvariate(left, weight / total)
        result.append(count)
        left -= count
        total -= weight
    return result + [left]


@cache
def emitted(sector, level=2, retained=True):
    rays, _ = references()[0][sector]
    host, donor = rays[:, 1], rays[:, level]
    launch = projector(np.kron(donor, host))
    land = projector(np.kron(host, rays[:, 2 if level == 1 else level]))
    effects = [projector(v) for v in rays.T] + [candidate.SECTORS[1-sector]]
    tables, receiver = [], np.zeros((6, 6), dtype=complex)
    weights = (1.0, 0.0) if level == 1 else (0.5, 0.5)
    for sign, ops in enumerate(branches()):
        if retained:
            pair = candidate.channel(ops, launch)
        else:
            separate = candidate.pair_kraus(candidate.seam_kraus(EDGE, (0.0, SETTING)[sign]))
            pair = weights[sign] * candidate.channel(separate, launch)
        tables.append([[candidate.probability(pair, np.kron(a, b)) for b in effects] for a in effects])
        gated = land @ pair @ land
        receiver += np.trace(gated.reshape(6, 6, 6, 6), axis1=0, axis2=2)
    return np.array(tables), receiver


@cache
def code(sector):
    axial, circular = mode_frame(EDGE, sector, SETTING)
    rails = np.column_stack((circular.conj(), circular)) @ np.array([[1, 1], [1, -1]]) / math.sqrt(2)
    u = candidate.seam_kraus(EDGE, SETTING)[sector]
    coin = (rails.conj().T @ u @ rails) / np.vdot(axial, u @ axial)
    if np.linalg.norm(u @ rails - rails @ coin) > 2e-12:
        raise ValueError("the native turned mark left the axial-blank code")
    return rails, coin


def modes(coin, q):
    nomination = np.diag(np.exp(np.array([-1j*q, 1j*q]))) @ coin
    # This polarizer is commissioned separately; temporal signs are read on real port arrays.
    signed_axis = (nomination.conj().T - nomination) / (2j)
    _, vectors = np.linalg.eigh(signed_axis)
    return [vectors[:, 1], vectors[:, 0]]


def interferometer(rng, wave, coin, guide, t, *, transport=True):
    actual = wave.copy()
    for _ in range(t):
        actual = evolve(actual, coin, guide, transport=transport)
    w = (1 - 2**-20)**guide["primitives"]
    loss, vacuum, marked = losses(w, t)
    z = np.vdot(wave, actual)
    data = {}
    for key, multiplier in AXES.items():
        signal = (multiplier * z).real
        plus = w**t * (1 + abs(z)**2 + 2*signal) / 4
        minus = w**t * (1 + abs(z)**2 - 2*signal) / 4
        data[key] = counts(rng, [plus, minus, vacuum + marked - plus - minus, *loss])
    return data


def position_pulses(rng, guide):
    n = len(guide["A"])
    w = (1 - 2**-20)**guide["primitives"]
    loss, _, _ = losses(w, 1, 0.0, 1.0)
    result = []
    for rail in range(2):
        launch = np.zeros((n, 2), dtype=complex)
        launch[0, rail] = 1
        received = evolve(launch, np.eye(2), guide)
        result.append(counts(rng, [*(w * np.sum(abs(received)**2, axis=1)), *loss], CLOCK_SHOTS))
    return result


def clock_read(rng, sector, visits):
    ground, excited = references()[0][sector][0].T[:2]
    u = sum(candidate.seam_kraus(EDGE, SETTING))
    ray = np.linalg.matrix_power(u, visits) @ ((ground + excited) / math.sqrt(2))
    return {key: counts(rng, [float(np.vdot(ray, effect @ ray).real)
                              for effect in analyzers(ground, excited, key)], CLOCK_SHOTS)
            for key in AXES}


def board_read(rng, level):
    guide = route(level)
    n = len(guide["A"])
    slots = 5 + 20 * guide["primitives"]
    board = {"owners": list(guide["cells"]), "primitive_exchanges": guide["primitives"], "slots": slots,
             "pulse": position_pulses(rng, guide), "hand": {str(t): clock_read(rng, 1, t)
                                                          for t in (1, slots, 2*slots)},
             "spatial": [], "sectors": {}}
    for i in range(n):
        space = np.exp(2j * np.pi * i * np.arange(n) / n) / math.sqrt(n)
        z = np.vdot(space, np.roll(space, -1))
        board["spatial"].append({key: counts(rng, [(1 + (a*z).real)/2, (1 - (a*z).real)/2], CLOCK_SHOTS)
                                 for key, a in AXES.items()})
    for b in (0, 1):
        rails, coin = code(b)
        census = {"upper": [], "lower": []}
        original = {name: rails.conj().T @ emitted(b, i)[1] @ rails for name, i in (("upper", 2), ("lower", 0))}
        phases, parked = [], {}
        for i in range(n):
            q = math.tau * i / n
            space = np.exp(1j*q*np.arange(n)) / math.sqrt(n)
            settings = []
            for spin in modes(coin, q):
                wave = space[:, None] * spin[None, :]
                settings.append([interferometer(rng, wave, coin, guide, t) for t in (1, 2)])
                for name in census:
                    census[name].append(float(np.vdot(spin, original[name] @ spin).real) / n)
                if i == n // 4 and not parked:
                    parked = interferometer(rng, wave, coin, guide, 1, transport=False)
            phases.append(settings)
        full = {name: counts(rng, [*p, 1-sum(p)]) for name, p in census.items()}
        board["sectors"][str(b)] = {"joint_winding_positive_negative_then_nonemission": full,
                                    "calibrated_temporal": phases, "parked_quarter_positive": parked}
    return board


def acquire(seed):
    rng = random.Random(seed)
    sources = {}
    for b in (0, 1):
        sources[str(b)] = {name: counts(rng, emitted(b, i, retained)[0])
                           for name, i, retained in (("upper", 2, True), ("lower", 0, True),
                                                    ("cold", 1, True), ("separate", 2, False))}
    return {"seed": seed, "source": sources, "source_clock": [clock_read(rng, b, 1) for b in (0, 1)],
            "boards": [board_read(rng, level) for level in range(3)]}
