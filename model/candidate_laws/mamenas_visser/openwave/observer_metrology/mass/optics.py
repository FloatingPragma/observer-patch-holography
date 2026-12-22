"""Two-mode optical contact and detector readings on an axial material guide."""

import numpy as np
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

MESH = 64
LENGTH = 2**20
SITES = LENGTH * MESH
SHOTS = 2**20
PHASE_SHOTS = 2**28
BANK_LIMIT = 100_000
LOG = np.log(2 * BANK_LIMIT / 0.01)
STAGES = ((128, 512), (2048, 32), (32768, 1))
SIGMA_X = np.array([[0, 1], [1, 0]])
FREQUENCY_UNIT = 2 * np.pi / LENGTH


def probability(value):
    p = np.asarray(value)
    if np.max(p) > 1 + 2e-7 or np.min(p) < -2e-7:
        raise ArithmeticError("Optical transfer lost its probability bound")
    return np.clip(np.around(p, 11), 0, 1)


def optical_step(n, ticks=1):
    return np.exp(-1j * abs(np.asarray(n)) * FREQUENCY_UNIT * ticks / MESH)


def reflection(coin, incident, outgoing, duration, routed=True, offset=0.0, area=1.0):
    """One total-momentum block per offered outgoing frequency. All spin exits retained."""
    outgoing = np.asarray(outgoing, dtype=int)
    sign = 1 if incident > 0 else -1
    q = sign * (abs(incident) + outgoing) * FREQUENCY_UNIT / MESH
    blocks = duration * MESH // 2
    eta = area * np.pi / (2 * blocks)
    shift = np.cos(2 * q)[:, None, None] * np.eye(2) - (
        1j * np.sin(2 * q)[:, None, None] * SIGMA_X
    )
    if not routed:
        shift = np.broadcast_to(np.eye(2), shift.shape)
    free = np.zeros((len(outgoing), 4, 4), dtype=complex)
    free[:, :2, :2] = optical_step(incident, 2) * (coin @ coin)
    free[:, 2:, 2:] = optical_step(outgoing, 2)[:, None, None] * (coin @ shift @ coin)
    free *= np.exp(-2j * offset / MESH)
    contact = np.kron(np.cos(eta) * np.eye(2) - 1j * np.sin(eta) * SIGMA_X, np.eye(2))
    amplitude = np.linalg.matrix_power(contact @ free, blocks)[:, :, 0]
    if np.max(abs(np.sum(abs(amplitude) ** 2, axis=1) - 1)) > 2e-7:
        raise ArithmeticError("Missing optical or matter branch")
    return probability(np.sum(abs(amplitude[:, 2:]) ** 2, axis=1)), eta


def scan(coin, incident, admission, rng, *, routed=True, offset=0.0, area=1.0):
    scans = []
    winner = None
    for stage, (duration, spacing) in enumerate(STAGES):
        radius = 2 * STAGES[stage - 1][1] if stage else 0
        low = max(winner - radius, 0) if stage else 0
        high = min(winner + radius, abs(incident)) if stage else abs(incident)
        offered = np.arange(low, high + 1, spacing)
        reflected, eta = reflection(
            coin, incident, offered, duration, routed, offset, area
        )
        counts = rng.binomial(SHOTS, admission, len(offered))
        reflected_hits = rng.binomial(counts, reflected)
        banks = np.column_stack(
            [offered, SHOTS - counts, counts - reflected_hits, reflected_hits]
        )
        fraction = reflected_hits / counts
        best = int(np.argmax(fraction))
        winner = int(offered[best])
        scans.append(banks.tolist())
    _, _, forward, backward = scans[-1][best]
    fraction = backward / (forward + backward)
    lower = fraction - np.sqrt(LOG / (2 * (forward + backward)))
    width = (
        None
        if lower <= 0
        else MESH * np.arcsin(min(1.0, 2 * np.sin(eta / 2) / np.sqrt(lower)))
    )
    return {
        "winning_magnitude": winner,
        "brightest_original_starts": SHOTS,
        "brightest_reflected": backward,
        "brightest_admitted": forward + backward,
        "conditional_reflection": fraction,
        "conditional_lower": max(0.0, lower),
        "interaction_detuning_bound": width,
    }, scans


def wavelength(winding, source_probability, rng):
    """Resolve the signed winding modulo the ring size using translated photon copies."""
    residue = 0
    records = []
    for bit in range(SITES.bit_length() - 1):
        modulus = 2 ** (bit + 1)
        separation = SITES // modulus
        angle = 2 * np.pi * ((winding - residue) % modulus) / modulus
        admitted = int(rng.binomial(SHOTS, source_probability))
        plus = int(rng.binomial(admitted, probability((1 + np.cos(angle)) / 2)))
        signed = (2 * plus - admitted) / max(1, admitted)
        if admitted == 0 or abs(signed) <= np.sqrt(2 * LOG / admitted):
            raise ValueError("Unresolved optical winding bit")
        records.append([separation, residue, SHOTS - admitted, plus, admitted - plus])
        if signed < 0:
            residue += modulus // 2
    if residue >= SITES // 2:
        residue -= SITES
    return {"winding": residue, "translation_counts": records}


def clock_phase(amplitude, admission, rng):
    rows = []
    for v in (amplitude.real, amplitude.imag):
        kept = int(rng.binomial(PHASE_SHOTS, admission))
        pos = int(rng.binomial(kept, probability((1 + v) / 2)))
        rows.append([PHASE_SHOTS - kept, pos, kept - pos])
    z = np.array([(p - m) / (p + m) for _, p, m in rows])
    radii = np.array([np.sqrt(2 * LOG / (p + m)) for _, p, m in rows])
    return {
        "counts_refused_positive_negative_XY": rows,
        "phase": float(np.arctan2(z[1], z[0])),
        "radius": float(np.arcsin(np.linalg.norm(radii) / np.linalg.norm(z))),
    }


def frequency(amplitude, admission, rng):
    short = clock_phase(amplitude(MESH), admission, rng)
    long = clock_phase(amplitude(16 * MESH), admission, rng)
    turns = round((16 * short["phase"] - long["phase"]) / (2 * np.pi))
    centre = (long["phase"] + 2 * np.pi * turns) / 16
    delta = long["radius"] / 16
    lower = max(short["phase"] - short["radius"], centre - delta)
    upper = min(short["phase"] + short["radius"], centre + delta)
    if lower > upper or short["radius"] + delta >= np.pi / 16:
        raise ArithmeticError("Clock did not uniquely resolve the long exposure")
    return {
        "chart_frequency": [float(np.clip(centre, lower, upper)), lower, upper],
        "long_turns": turns,
        "short": short,
        "long": long,
    }


def masses(momentum, transferred, width):
    m, low, high = transferred
    low -= width
    high += width
    result = {"energy_transfer": [m, low, high]}
    if low <= 0 or m <= 0:
        result["status"] = (
            "Zero energy transfer allowed. No finite recoil mass resolved."
        )
        return result
    result["status"] = "positive resolved recoil"
    result["continuum_mass"] = [
        rest.continuum_mass(momentum, t, 1.0) for t in (m, high, low)
    ]
    result["finite_mass"] = [
        MESH * rest.finite_gap(momentum / MESH, t / MESH) for t in (m, high, low)
    ]
    return result


def clock_stop(bits, ticks):
    complete, left = divmod(ticks - 1, sum(bits))
    return (
        complete * len(bits) + int(np.flatnonzero(np.cumsum(bits) == left + 1)[0]) + 1
    )


def calibrate_speed(rng):
    records = {}
    for sign in (-1, 1):
        wave = np.zeros(129)
        wave[64] = 1
        for _ in range(32):
            wave = np.roll(wave, sign)
        readings = rng.multinomial(SHOTS, wave**2)
        stations = np.flatnonzero(readings)
        if len(stations) != 1:
            raise ArithmeticError("Probe pulse did not reach a single station")
        destination = int(stations[0])
        records[str(sign)] = {
            "from": 64,
            "to": destination,
            "ticks": 32,
            "counts": int(readings[destination]),
            "speed_in_chart_units": abs(destination - 64) / 32,
        }
    return records
