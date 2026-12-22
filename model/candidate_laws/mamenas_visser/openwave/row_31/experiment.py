"""Finite spatial-phase spectroscopy on two equally booked copies of each triplet."""
from __future__ import annotations

import base64
from itertools import combinations
import math
import zlib

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.sparse.csgraph import shortest_path
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import cell, federation

from ..clock_readout import angle_read, material_hand
from ..row_02.acquisition import histogram, mode_frame
from ..row_03.measure import SMALL

BOOK_SHOTS = 2**36
SPIN_SHOTS = 2**24
SPECTRUM_SHOTS = 2**20
SPATIAL_SHOTS = 2**18
COMPARISONS = 4096
WAITS = 256
CHECK_WAITS = (0, 1, 8, 32)
SEEDS = (31021, 31079)
NOMINAL = math.sqrt(2/3)
VACUUM = np.eye(3) / math.sqrt(3)
FREQUENCIES = 2 * np.pi * np.fft.fftfreq(WAITS)


def locations(board):
    center = next(p for p in range(12) if len(board.neighbours[p]) == 5)
    near = board.neighbours[center]
    pair = next((a, b) for a, b in combinations(near, 2) if b in board.neighbours[a])
    return center, near, pair


def book(edges, center, rng):
    """Copies for each individual SWAP are independently prepared whole specimens."""
    p_ab = np.where((edges == center).any(axis=1), .5, 2/3)
    probabilities = np.column_stack((np.full(len(edges), 2/3), np.full(len(edges), 2/3), p_ab))
    counts = rng.binomial(BOOK_SHOTS, probabilities)
    return counts, contrasts(counts)


def contrasts(counts):
    a, b, ab = np.asarray(counts, dtype=np.int64).T
    return np.sqrt(np.clip(2 * (a + b - 2 * ab) / BOOK_SHOTS, 0, 2))


def pack_counts(counts):
    raw = counts.astype("<u8", copy=False).tobytes()
    return {"shape": list(counts.shape), "layout": "stored seam order, [AA+, BB+, AB+], little-endian uint64, zlib/base64",
            "shots_per_bank": BOOK_SHOTS, "bytes": base64.b64encode(zlib.compress(raw, 9)).decode("ascii")}


def unpack_counts(record):
    raw = zlib.decompress(base64.b64decode(record["bytes"]))
    return np.frombuffer(raw, dtype="<u8").reshape(record["shape"])


def rotations(edges, settings):
    coords = law.port_vectors()[0]
    left, right = coords[edges[:, 0] % 12], coords[edges[:, 1] % 12]
    s = settings[:, None]
    rotvec = -law.THETA * (s * (left + right) / 4 + s**2 * np.cross(left, right) / 8)
    return Rotation.from_rotvec(rotvec).as_matrix(), np.linalg.norm(rotvec, axis=1)


def period(board, steps, angles):
    net = np.tile(np.eye(3), (board.n, 1, 1))
    path = np.zeros(board.n)
    for (a, b), step, angle in zip(board.seams, steps, angles, strict=True):
        net[a] = step @ net[a]
        net[b] = step @ net[b]
        path[a] += angle
        path[b] += angle
    return net, path


def interval(plus, shots):
    tail = .01 / (2 * COMPARISONS)
    lower = beta.ppf(tail, plus, shots - plus + 1) if plus else 0.
    upper = beta.ppf(1-tail, plus + 1, shots - plus) if plus < shots else 1.
    return np.array([lower, upper])


def spin_read(rotation, rng):
    """Full four-effect spin/sector record on independent probes at held settings."""
    trace_bounds = np.zeros(2)
    records = []
    for effects in SMALL:
        received = rotation @ effects[2] @ rotation.T
        probabilities = [np.trace(effect @ received).real for effect in effects] + [0.]
        raw = histogram(rng, probabilities, SPIN_SHOTS)
        trace_bounds += 2 * np.sqrt(interval(raw["draws"][2], SPIN_SHOTS)) - 1
        records.append(raw)
    bounds = np.arccos(np.clip((trace_bounds[::-1] - 1) / 2, -1, 1))
    return {"xyz_minus_zero_plus_other": records, "angle_interval": bounds.tolist()}


def local_tag(center, p):
    edge = tuple(sorted((center, p)))
    axial, positive = mode_frame(edge, 0, NOMINAL)
    v = np.column_stack((positive[:3].conj(), axial[:3], positive[:3]))
    return v @ np.roll(np.eye(3), 1, axis=0) @ v.conj().T / math.sqrt(3)


def native_history(net, pair, tags, sign, waits=WAITS):
    values = np.stack(tags).copy()
    values[1] *= sign
    values /= math.sqrt(2)
    step = net[list(pair)]
    evolution = []
    for _ in range(waits):
        evolution.append(values)
        values = step @ values @ step.transpose(0, 2, 1)
    return np.array(evolution)


def remote_standard(board, net, center, tag, rng):
    distances = shortest_path(board.adjacency(), indices=center, unweighted=True, directed=False)
    address = int(np.argmax(distances))
    value = tag.copy()
    waits = []
    for _ in range(WAITS):
        waits.append(value)
        value = net[address] @ value @ net[address].T
    return {"address": address, "distance": int(distances[address]),
            "temporal": histogram(rng, frequency_law(np.array(waits)), SPECTRUM_SHOTS)}


def compare_spectra(first, second):
    a, b = [np.asarray(bank["temporal"]["draws"]) / SPECTRUM_SHOTS for bank in (first, second)]
    empirical = float(np.sum(abs(a-b))/2)
    # Expected TV of each empirical law <= sqrt((K-1)/N)/2 by Cauchy-Schwarz.
    # Replacing one draw changes its TV by <=1/N. Use McDiarmid and a union bound.
    radius = math.sqrt((len(a)-1)/SPECTRUM_SHOTS) + 2 * math.sqrt(
        math.log(COMPARISONS/.01)/(2*SPECTRUM_SHOTS))
    return {"empirical_tv": empirical, "simultaneous_tv_interval":
            [max(0., empirical-radius), min(1., empirical+radius)]}


def exchange_history(board, steps, center, pair, tags, sign, waits=WAITS):
    """Exact restriction of the whole-twin-site SWAP to one traceless site mark."""
    values = np.zeros((board.n, 3, 3), dtype=complex)
    values[pair[0]], values[pair[1]] = tags[0] / math.sqrt(2), sign * tags[1] / math.sqrt(2)
    swap_phase = np.exp(2j * np.pi/4)
    stay, hop = (1 + swap_phase) / 2, (1 - swap_phase) / 2
    evolution = []
    for _ in range(waits):
        evolution.append(values.copy())
        for (a, b), step in zip(board.seams, steps, strict=True):
            va, vb = step @ values[a] @ step.T, step @ values[b] @ step.T
            if center != a and center != b:
                va, vb = stay * va + hop * vb, hop * va + stay * vb
            values[a], values[b] = va, vb
    return np.array(evolution)


def frequency_law(history):
    amplitude = np.fft.fft(history, axis=0) / len(history)
    return np.sum(abs(amplitude)**2, axis=tuple(range(1, amplitude.ndim)))


def phase_bank(history_pair, tags, rng):
    """Fully local +, -, complement at each site with the two outcomes compared."""
    vacuum = VACUUM.ravel()
    effects = []
    for tag in tags:
        plus, minus = ((vacuum + s * tag.ravel()) / math.sqrt(2) for s in (1, -1))
        pp, pm = np.outer(plus, plus.conj()), np.outer(minus, minus.conj())
        effects.append([pp, pm, np.eye(9) - pp - pm])
    records = {}
    for n in CHECK_WAITS:
        a, b = history_pair[n].reshape(2, 9)
        joint = np.outer(a, vacuum) + np.outer(vacuum, b)
        probs = [[np.linalg.norm(pa @ joint @ pb.T)**2 for pb in effects[1]] for pa in effects[0]]
        records[str(n)] = histogram(rng, probs, SPATIAL_SHOTS)
    return records


def address_banks(history, pair_indices, rng):
    records = {}
    for n in CHECK_WAITS:
        weights = np.sum(abs(history[n])**2, axis=(1, 2))
        a, b = weights[list(pair_indices)]
        records[str(n)] = histogram(rng, [a, b, weights.sum() - a - b], SPATIAL_SHOTS)
    return records


def targets(near_spin, far):
    angles = np.array([bank["angle_interval"] for bank in near_spin.values()])
    ground = -2 * angles.max(axis=0)[::-1]
    gap = [-angles[:, 0].min(), -far]
    bands = {}
    for n in (2, 3):
        fraction = 1 / n**2
        target = (1 - fraction) * np.array([-far, far]) + fraction * ground
        bands[str(n)] = {"binding_fraction": fraction, "target": target.tolist(),
                         "inside_empty_gap": bool(gap[0] < target[0] <= target[1] < gap[1])}
    return {"separated_all_line_bound": [-far, far], "lowest_line_interval": ground.tolist(),
            "empty_open_interval": gap, "held": bands}


def arm(board, rng, reference_rng, *, source=True, control=False):
    center, near, pair = locations(board)
    edges = np.array(board.seams)
    plus, settings = book(edges, center if source else -1, rng)
    steps, angles = rotations(edges, settings)
    net, path = period(board, steps, angles)
    near_spin = {str(x): spin_read(net[x], rng) for x in near}
    remote = [p for p in range(board.n) if p != center and p not in near]
    far = 2 * max(path[remote])
    if np.delete(path, center).max() * 2 >= np.pi:
        raise ArithmeticError("unwrapped spectral chart needed")
    held = targets(near_spin, far) if source else None
    tags = tuple(local_tag(center, p) for p in pair)
    core_edge = tuple(sorted((center, near[0])))
    clock_setting = settings[board.seams.index(core_edge)]
    clock = material_hand(core_edge, 1, clock_setting, 1, rng, SPIN_SHOTS) if source else None
    lines, laws, changed, exchange_laws = {}, [], {}, []
    for label, sign in (("even", 1), ("odd", -1)):
        history = native_history(net, pair, tags, sign)
        law_bins = frequency_law(history)
        laws.append(law_bins)
        bank = histogram(rng, law_bins, SPECTRUM_SHOTS)
        if held:
            counts = np.asarray(bank["draws"])
            # The true spectral interval and the nearest bin center have different meanings.
            bank["held_bin_draws"] = {}
            for key, item in held["held"].items():
                lo, hi = item["target"]
                selected = abs(FREQUENCIES - (lo + hi)/2) <= (hi-lo)/2 + np.pi/WAITS
                bank["held_bin_draws"][key] = {
                    "indices_of_bins_touching_interval": np.flatnonzero(selected).tolist(),
                    "draws": int(counts[selected].sum())}
        lines[label] = {"temporal": bank, "spatial_signs": phase_bank(history, tags, rng),
                        "addresses_a_b_other": address_banks(history, (0, 1), rng)}
        if control:
            exchange = exchange_history(board, steps, center, pair, tags, sign)
            altered = frequency_law(exchange)
            exchange_laws.append(altered)
            changed[label] = {"temporal": histogram(rng, altered, SPECTRUM_SHOTS),
                              "addresses_a_b_other": address_banks(exchange, pair, rng)}
    remote_actual = np.arccos(np.clip((np.trace(net[remote], axis1=1, axis2=2)-1)/2, -1, 1))
    record = {"center": center, "near": near, "pair": pair, "seams": len(edges), "ports": board.n,
              "swap": pack_counts(plus), "spin_returns": near_spin,
              "largest_remote_angle_from_word": float(max(remote_actual)), "source": source,
              "material_hand": clock, "material_angle": angle_read(clock, COMPARISONS) if clock else None,
              "conditional_spectral_test": held, "native": lines,
              "distant_material": remote_standard(board, net, center, tags[0], reference_rng),
              "native_count_comparison": compare_spectra(lines["even"], lines["odd"]),
              "native_even_odd_tv": float(np.sum(abs(laws[0] - laws[1]))/2)}
    if control:
        record["changed_exchange"] = changed
        record["exchange_even_odd_tv"] = float(np.sum(abs(exchange_laws[0] - exchange_laws[1]))/2)
        record["exchange_count_comparison"] = compare_spectra(changed["even"], changed["odd"])
    return record


def summary(record):
    test = record["conditional_spectral_test"]
    def peak(name):
        bank = record["native"][name]["temporal"]
        return float(FREQUENCIES[np.argmax(bank["draws"])])
    out = {"native_even_odd_bin_law_tv": record["native_even_odd_tv"], "largest_bins": [peak("even"), peak("odd")],
           "period_clock_interval": record["material_angle"]}
    if test:
        out.update(test)
        g_lo, g_hi = test["lowest_line_interval"]
        t_lo, t_hi = record["material_angle"]
        out["lowest_line_per_material_radian"] = [g_lo / t_lo, g_hi / t_hi]
    if "changed_exchange" in record:
        out["exchange_even_odd_bin_law_tv"] = record["exchange_even_odd_tv"]
        out["exchange_escaped_counts_at_wait_one"] = [
            record["changed_exchange"][mode]["addresses_a_b_other"]["1"]["draws"][2] for mode in ("even", "odd")]
    return out


def run():
    """Replay the independent one-, 20- and 320-cell paired-triplet orbital studies."""
    records, summaries = {}, {}
    for seed in SEEDS:
        rng = np.random.Generator(np.random.PCG64(seed))
        reference_rng = np.random.Generator(np.random.PCG64(seed + 50000))
        arms = {}
        for board in (cell(), federation(0), federation(2)):
            arms[str(board.cells)] = arm(board, rng, reference_rng, control=board.cells == 1)
        arms["1_uniform"] = arm(cell(), rng, reference_rng, source=False)
        records[str(seed)] = arms
        summaries[str(seed)] = {name: summary(record) for name, record in arms.items()}
    return {"row": 31, "law": "Mamenas–Visser, Q_p=0", "waits": WAITS,
            "unsigned_bin_angular_frequencies": FREQUENCIES.tolist(), "summary": summaries, "laboratories": records}
