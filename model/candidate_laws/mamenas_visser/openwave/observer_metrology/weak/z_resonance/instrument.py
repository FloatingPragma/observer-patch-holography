"""Spin clocks, phase-sensitive neutral production and blind live receivers."""

import numpy as np
from scipy.special import betaincinv

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from .. import __main__ as weak

SHOTS = 2**30
CHART_SHOTS = 2**34
LIMIT = 2**18
TAIL = 0.01 / (2 * LIMIT)
SPIN_ERR = np.sqrt(2 * np.log(1 / TAIL) / SHOTS)
T = 64
STOPS = np.arange(T)
AXES = np.eye(3)
SPIN_BASES = np.stack([np.linalg.eigh(1j * law.hat(e))[1] for e in AXES])
SETTINGS = ("real", "circular_plus", "circular_minus", "cut", "independent_book")
ARMS = ("weak", "mirror", "ordinary", "photon_alone", "Z_alone")
SOURCES = ("neutral", "left", "right")
RECEIVERS = ("neutral", "right")


def draw(rng, probabilities, starts=SHOTS):
    p = np.asarray(probabilities, float)
    if p.min() < -5e-12 or abs(p.sum() - 1) > 5e-12:
        raise ValueError(f"Incomplete detector {p}")
    p = np.maximum(p.round(14), 0)
    return rng.multinomial(starts, p / p.sum())


def proportion(hits, n, tail=TAIL):
    """An estimate and simultaneous Clopper-Pearson endpoints."""
    k = np.asarray(hits, dtype=float)
    lo = np.where(k == 0, 0, betaincinv(k, n - k + 1, tail))
    hi = np.where(k == n, 1, 1 - betaincinv(n - k, k + 1, tail))
    return np.stack([k / n, lo, hi], axis=-1)


def difference(a, b):
    return np.array([a[0] - b[0], a[1] - b[2], a[2] - b[1]])


def asymmetry(a, b):
    def value(x, y):
        return (x - y) / (x + y)

    if a[1] + b[1] <= 0:
        return None
    return np.array([value(a[0], b[0]), value(a[1], b[2]), value(a[2], b[1])])


def spin_counts(turn, rng, full=False):
    """Cartesian spin preparations and analyzers. Outcomes are −1, 0, +1."""
    columns = []
    for k, basis in enumerate(SPIN_BASES):
        output = turn @ basis[:, -1]
        measured = SPIN_BASES if full else [basis]
        columns.append([draw(rng, abs(target.conj().T @ output) ** 2) for target in measured])
    return np.asarray(columns) if full else np.asarray(columns)[:, 0]


def spin_mean(counts):
    return (counts[..., 2] - counts[..., 0]) / SHOTS


def line(counts):
    cosine = (spin_mean(counts).sum() - 1) / 2
    return np.arccos(np.clip(cosine + np.array([0, 1.5 * SPIN_ERR, -1.5 * SPIN_ERR]), -1, 1))


def bisector(counts):
    u, _, v = np.linalg.svd(spin_mean(counts).T)
    polar = u @ np.diag([1, 1, np.linalg.det(u @ v)]) @ v
    # The matrix R−I has the rotation axis as its right null direction.
    axis = np.linalg.svd(polar - np.eye(3))[2][-1]
    axis *= np.sign(axis[np.argmax(abs(axis))])
    e = AXES[np.argmin(abs(axis))]
    cross = e - np.dot(axis, e) * axis
    return (axis + cross / np.linalg.norm(cross)) / np.sqrt(2)


def circular(axis):
    _, basis = np.linalg.eigh(1j * law.hat(axis))
    return (basis[:, -1], basis[:, 0])


def fourier(rate, frequency):
    cosine = np.cos(STOPS * frequency)
    weight = cosine - cosine.mean()
    weight /= abs(weight).sum()
    lo = np.where(weight >= 0, rate[:, 1], rate[:, 2])
    hi = np.where(weight >= 0, rate[:, 2], rate[:, 1])
    return np.array([weight @ rate[:, 0], weight @ lo, weight @ hi])


def live_records(word, terminal, axis, setting, rng):
    signs = circular(axis)
    host = {"circular_plus": signs[0], "circular_minus": signs[1]}.get(setting, axis)
    d = float(np.clip(1 - abs(np.vdot(host, terminal @ host)) ** 2, 0, 1))
    if setting == "cut":
        d = 0.0
    clamp = np.array([draw(rng, [1, 0])[1], draw(rng, [1 - d, d])[1]])
    out = []
    for emitter in signs:
        source = emitter
        stops = []
        for _ in STOPS:
            minus = (1 - abs(np.vdot(host, source)) ** 2) / 2
            if setting == "independent_book":
                minus = 1 / 3
            # AB+ stay/dark, AB− stay/dark, wrong material sector.
            stops.append(draw(rng, [1 - minus, 0, minus * (1 - d), minus * d, 0]))
            source = word @ source
        out.append(stops)
    return {"clamp_dark": clamp, "joint": np.array(out)}


def live_read(raw, frequency):
    bins = raw["joint"]
    hits = bins[:, :, 1] + bins[:, :, 3]
    dark = proportion(hits, SHOTS)
    minus = proportion(bins[:, :, 2] + bins[:, :, 3], SHOTS)
    clamp = proportion(raw["clamp_dark"], SHOTS)
    # All 64 delay banks have equal starts; propagate the simultaneous
    # per-delay bounds so no iid assumption over different times is needed.
    average = dark.mean(axis=1)
    departures = dark[:, :, 0]
    pred_lo = (1 - minus[:, :, 2]) * clamp[0, 1] + minus[:, :, 1] * clamp[1, 1]
    pred_hi = (1 - minus[:, :, 1]) * clamp[0, 2] + minus[:, :, 2] * clamp[1, 2]
    forecast = clamp[0, 0] + minus[:, :, 0] * (clamp[1, 0] - clamp[0, 0])
    gaps = [0.0, -2 * np.pi / T, 2 * np.pi / T]
    return {
        "means_by_sign": average, "integrated_asymmetry": asymmetry(*average),
        "dark_difference_at_zero": difference(dark[0, 0], dark[1, 0]),
        "clamped_dark": clamp,
        "clamp_predictions_overlap": int(((pred_lo <= dark[:, :, 2]) & (dark[:, :, 1] <= pred_hi)).sum()),
        "largest_clamp_residual": abs(forecast - departures).max(),
        "fourier_centre_lower_upper": [[fourier(row, frequency + gap) for gap in gaps] for row in dark],
        "handed_moment": difference(fourier(dark[0], frequency), fourier(dark[1], frequency)),
    }


def spectrum(gw, gy):
    mass, channels, currents = weak.setup("endpoint_everywhere", gw, gy)
    H = weak.field_spectrum(mass, 0)[0]
    poles, coupling = [], []
    for name in ("photon+", "Z"):
        v = channels[name][0]
        x = weak.source_vector(H, v, True)
        energy = np.vdot(x, H @ x).real
        if np.linalg.norm(H @ x - energy * x) > 1e-11:
            raise ValueError("Mode is not a standing energy eigenstate")
        poles.append(energy)
        # Exact absorption amplitude of the finite one-unit-time matter gate.
        diag = weak.matter.absorption(v, currents)
        if np.linalg.norm(diag - np.diag(diag.diagonal())) > 1e-12:
            raise ValueError("Matter charge may change on the two neutral fields")
        coupling.append(abs(diag.diagonal()[:3]) ** 2)
    return np.array(poles), np.array(coupling)


def chart_records(poles, strengths, arm, frequency, rng):
    """Equal hidden mixture of fields, with retained rejection at every step."""
    strength = strengths.copy()
    if arm == "mirror":
        strength[1, [1, 2]] = strength[1, [2, 1]]
    if arm == "ordinary":
        strength[1, 1:] = strength[1, 1:].mean()
    if arm == "photon_alone":
        strength[1] = 0
    if arm == "Z_alone":
        strength[0] = 0
    delay = abs(np.exp(1j * (frequency - poles[:, None]) * STOPS).mean(axis=1)) ** 2
    records = {}
    for target, idx in (("neutral", 0), ("right", 2)):
        rows = []
        for emitter in range(3):
            production = strength[:, emitter]
            absorbed = production * delay * strength[:, idx]
            # Marginalize the blind source coin before the terminal count.
            outcomes = np.array([1 - production, production * (1 - delay),
                                 production * delay - absorbed, absorbed, np.zeros(2)])
            rows.append(draw(rng, outcomes.mean(axis=1), CHART_SHOTS))
        records[target] = np.array(rows)
    return records


def chart_read(raw):
    result = {}
    for name, rows in raw.items():
        rates = proportion(rows[:, 3], CHART_SHOTS)
        result[name] = {"absorption_by_source": rates, "left_right": asymmetry(rates[1], rates[2])}
    return result


def current_prediction(lab):
    j = lab["endpoint_everywhere"]["vertices"]
    low, high = [np.sort(np.sin(j[k]) ** 2) for k in ("ZL", "ZR")]
    return asymmetry(np.r_[low.mean(), low], np.r_[high.mean(), high])[1:]


def terminal_gate(port, word):
    neighbors = sorted(next(p for p in edge if p != port) for edge in law.LABELLING if port in edge)
    far = next((q for q in neighbors if word[q] == word[port]), neighbors[0])
    return far, rest.turn(tuple(sorted((port, far))), np.sqrt(2), word[port])
