"""Coincident source, booking and receiving records on all mirrored cell links."""
from __future__ import annotations

import base64
from functools import cache
import math
import zlib

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..clock_readout import angle_read, material_hand
from ..row_02.acquisition import histogram

SEEDS = (251403, 251411)
SHOTS = 2**20
CLOCK_SHOTS = 2**22
FAMILY = 16384
EPSILON = math.sqrt(math.log(2 * FAMILY / .01) / (2 * SHOTS))
FIRING = math.sqrt(2)
STOPS = (1, 4)
SETTINGS = ("linear", "linear_reversed_service", "axial_polarimeter", "helicity_polarimeter")
SOURCE_SIGNS = (1, -1)
DIRECTIONS = (1, -1)
LINE = np.array([1., 2., 4.]) / math.sqrt(21)


def geometry():
    vectors, conjugate = law.port_vectors()
    antipodes = np.argmin(np.linalg.norm(vectors[None] + vectors[:, None], axis=2), axis=1)
    if not (np.array_equal(vectors[antipodes], -vectors) and np.array_equal(conjugate[antipodes], -conjugate)):
        raise ValueError("inversion fails to pair both material frames")
    directed = sorted({k for edge in law.LABELLING for k in (edge, edge[::-1])})
    mirror = {e: (int(antipodes[e[0]]), int(antipodes[e[1]])) for e in directed}
    if any(mirror.get(m) != e or m == e for e, m in mirror.items()):
        raise ValueError("inversion fails to pair the oriented cell seams")
    return vectors, [(e, m) for e, m in mirror.items() if e < m]


def spin(axis):
    """Triplet effects in signed reading order +1, 0, −1."""
    j = 1j * law.hat(axis)
    square = j @ j
    return np.stack(((square + j)/2, np.eye(3) - square, (square - j)/2))


def cutoff(x):
    return float(np.clip(x, 0, 1))


def screen(setting, axis, direction):
    if setting.startswith("linear"):
        return np.outer(LINE, LINE)
    if setting.startswith("tilt"):
        return spin(LINE)[0 if setting.startswith("tilt_plus") else 2]
    polarization = direction if setting == "helicity_polarimeter" else 1
    return spin(axis)[1-polarization]


@cache
def turn(edge):
    return law.seam_kraus(edge, FIRING)[0][:3, :3]


def branch_probabilities(edge, axis, h, blank, visits):
    """All public SWAP words and joint terminal spin/arrival outcomes.

    Both stocks are pure. The native turns apply the same unitary to each
    endpoint, preserving their overlap on every prior word. AA and BB are
    always plus and each 1 in the word stands for AB minus.
    """
    effects = spin(axis)
    rho = effects[1-h]
    firing_probability = cutoff((1 - np.trace(rho @ blank).real)/2)
    steps = turn(edge)
    rotation = np.eye(3)
    tables = []
    for _ in range(visits + 1):
        source_final = rotation @ rho @ rotation.conj().T
        screen_final = rotation @ blank @ rotation.conj().T
        src = np.r_[[np.trace(e @ source_final).real for e in effects], 0.]
        same = cutoff(np.trace(blank @ screen_final).real)
        tables.append(np.outer(src, [same, 1-same, 0.]))
        rotation = steps @ rotation
    complete = np.empty((2**visits, 4, 3))
    for word in range(2**visits):
        k = word.bit_count()
        complete[word] = firing_probability**k * (1-firing_probability)**(visits-k) * tables[k]
    return complete


def pack(draws):
    values = np.asarray(draws, dtype="<u4")
    return {"shape": values.shape, "zlib_base64": base64.b64encode(zlib.compress(values.tobytes())).decode("ascii")}


def unpack(record):
    raw = zlib.decompress(base64.b64decode(record["zlib_base64"]))
    return np.frombuffer(raw, dtype="<u4").reshape(record["shape"])


def asymmetry(rates):
    """Rows pair positive and negative polar directions, columns source spin +/−."""
    forward_backward = rates[0] - rates[1]
    return float((forward_backward[0]-forward_backward[1])/2), float(forward_backward[0])


def clip_interval(x, r):
    return [max(-1., x-r), min(1., x+r)]


def assay(pair, axis, visits, setting, rng):
    # Preserve raw ordering [direction][axial source spin][booking word][final spin][screen].
    draws, measured, exact = [], np.zeros((2, 2)), np.zeros((2, 2))
    for i, (edge, direction) in enumerate(zip(pair, DIRECTIONS, strict=True)):
        service = edge[::-1] if setting.endswith("_reversed_service") else edge
        blank = screen(setting, axis, direction)
        raw = []
        for j, h in enumerate(SOURCE_SIGNS):
            law_table = branch_probabilities(service, axis, h, blank, visits)
            bank = np.asarray(histogram(rng, law_table, SHOTS)["draws"])
            measured[i, j] = bank[:, :, 1].sum() / SHOTS
            exact[i, j] = law_table[:, :, 1].sum()
            raw.append(bank)
        draws.append(raw)
    a, b = asymmetry(measured)
    return {"counts": pack(draws), "click_rates": measured.tolist(), "spin_direction_A": a,
            "A_simultaneous_99": clip_interval(a, 2*EPSILON), "forward_minus_back_spin_plus": b,
            "single_spin_simultaneous_99": clip_interval(b, 2*EPSILON),
            "exact_spin_direction_A": asymmetry(exact)[0]}


def embed(rho, sector):
    out = np.zeros((6, 6), complex)
    which = slice(3*sector, 3*(sector+1))
    out[which, which] = rho
    return out


def transfer_probabilities(edge, axis, h, outbound, controlled):
    source, blank = embed(spin(axis)[1-h], 1), embed(np.outer(LINE, LINE), 0)
    # Different sectors give AB minus on half of all independent fresh comparisons.
    firing = (1-law.probability(source, blank))/2
    select = embed(spin(outbound)[0], 1)
    rest = np.eye(6) - select
    original = np.kron(source, blank)
    active = original
    if controlled:
        active = np.kron(blank, select @ source @ select) + np.kron(rest @ source @ rest, blank)
    both = law.pair_kraus(law.seam_kraus(edge, FIRING))
    branches = [(1-firing)*original, firing*law.channel(both, active)]
    # Complete counting grid [word][source sector][receiver sector].
    return np.array([b.diagonal().real.reshape(2, 3, 2, 3).sum(axis=(1, 3)) for b in branches])


def transfer(pair, axis, rng):
    result = {}
    for controlled in (False, True):
        draws, rates = [], np.zeros((2, 2))
        for i, (edge, d) in enumerate(zip(pair, DIRECTIONS, strict=True)):
            raw = []
            for j, h in enumerate(SOURCE_SIGNS):
                p = transfer_probabilities(edge, axis, h, d*axis, controlled)
                bank = np.asarray(histogram(rng, p, SHOTS)["draws"])
                rates[i, j] = bank[:, 0, 1].sum()/SHOTS
                raw.append(bank)
            draws.append(raw)
        a, _ = asymmetry(rates)
        result["selective_exchange" if controlled else "native"] = {
            "counts": np.asarray(draws).tolist(), "transported_sector_rates": rates.tolist(),
            "spin_direction_A": a, "A_simultaneous_99": clip_interval(a, 2*EPSILON)}
    return result


def clocks(pair, rng):
    record = {}
    angles = []
    for i, edge in enumerate(pair):
        for rev in (False, True):
            step = edge[::-1] if rev else edge
            rows = []
            for k in range(max(STOPS) + 1):
                bank = material_hand(step, 1, FIRING, k, rng, CLOCK_SHOTS)
                phase = angle_read(bank, FAMILY)
                rows.append({"ramsey": {key: val["draws"] for key, val in bank.items()}, "angle_99": phase})
                if k:
                    first = rows[1]["angle_99"]
                    turns = range(math.ceil((k*first[0] - phase[1]) / math.tau),
                                  math.floor((k*first[1] - phase[0]) / math.tau) + 1)
                    if list(turns) != [0]:
                        raise ValueError("the one-firing calibration fails to resolve this clock winding")
                if k == max(STOPS):
                    angles.append(phase)
            record[f"{i}_{int(rev)}"] = rows
    bounds = [max(x[0] for x in angles), min(x[1] for x in angles)]
    if not 0 < bounds[0] <= bounds[1] < np.pi:
        raise ValueError("the four-visit mirror clocks disagree or have an unresolved principal angle")
    return record


def tilted_screens(pairs, coords, seed):
    """Independent mirrored receivers with a fixed axial tilt and its reversal."""
    rng = np.random.default_rng(seed)
    records, summaries = [], {}
    controls = ("tilt_plus", "tilt_minus", "tilt_plus_reversed_service", "tilt_minus_reversed_service")
    for pair in pairs:
        p, q = pair[0]
        axis = coords[q] - coords[p]
        axis /= np.linalg.norm(axis)
        fields = {str(n): {s: assay(pair, axis, n, s, rng) for s in controls} for n in STOPS}
        records.append({"links": pair, "visits": fields})
    for n in STOPS:
        rows = [r["visits"][str(n)] for r in records]
        peak = max(range(len(rows)), key=lambda i: abs(rows[i]["tilt_plus"]["spin_direction_A"]))
        average = lambda row, s, t: (row[s]["spin_direction_A"] + row[t]["spin_direction_A"]) / 2
        intervals = {k: [clip_interval(average(row, "tilt_plus", ctrl), 2*EPSILON) for row in rows]
                     for k, ctrl in (("polarity", "tilt_minus"), ("service", "tilt_plus_reversed_service"))}
        summaries[str(n)] = {
            "resolved_pairs": sum(not (r["tilt_plus"]["A_simultaneous_99"][0] <= 0 <=
                                       r["tilt_plus"]["A_simultaneous_99"][1]) for r in rows),
            "largest_pair": records[peak]["links"],
            "largest_pair_intervals": {s: rows[peak][s]["A_simultaneous_99"] for s in controls},
            "equal_mixture_intervals_envelope": {k: [min(a[0] for a in v), max(a[1] for a in v)]
                                                 for k, v in intervals.items()},
            "every_mixture_includes_zero": all(a[0] <= 0 <= a[1] for v in intervals.values() for a in v)}
    return {"seed": seed, "records": records, "summary": summaries}


def run():
    """Replay directional comparisons on the native cell and the two sensitivity controls."""
    positions, pairs = geometry()
    # Rotation angle from the public turn; the Ramsey arrays at the first pair
    # provide an independent physical calibration for all internal orientations.
    turns = [law.seam_kraus(e, FIRING)[1][3:, 3:] for pair in pairs for e in pair]
    traces = [np.trace(x).real for x in turns]
    if np.ptp(traces) > 1e-12:
        raise ValueError("native clock changes with cell orientation")
    labs, summaries = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        records = []
        for pair in pairs:
            p, q = pair[0]
            axis = positions[q] - positions[p]
            axis /= np.linalg.norm(axis)
            launch = {str(h): histogram(rng, [law.probability(spin(axis)[1-h], e) for e in spin(axis)] + [0.], SHOTS)["draws"]
                      for h in SOURCE_SIGNS}
            visits = {str(n): {s: assay(pair, axis, n, s, rng) for s in SETTINGS} for n in STOPS}
            records.append({"oriented_links": pair, "axial_spin_axis": axis.tolist(), "launch_spin": launch,
                            "visits": visits, "joint_tag_transfer": transfer(pair, axis, rng)})
        clock = clocks(pairs[0], rng)
        s = {}
        for n in STOPS:
            summary = {}
            for setting in SETTINGS:
                cases = [r["visits"][str(n)][setting] for r in records]
                weakest = min(x["A_simultaneous_99"][0] for x in cases)
                largest = max(x["A_simultaneous_99"][1] for x in cases)
                peak = max(range(len(cases)), key=lambda i: abs(cases[i]["forward_minus_back_spin_plus"]))
                summary[setting] = {"all_link_A_intervals_envelope": [weakest, largest],
                    "single_spin_max_pair": records[peak]["oriented_links"],
                    "largest_single_spin_magnitude": abs(cases[peak]["forward_minus_back_spin_plus"]),
                    "contains_zero_every_link": all(x["A_simultaneous_99"][0] <= 0 <= x["A_simultaneous_99"][1] for x in cases)}
            s[str(n)] = summary
        planted = [r["joint_tag_transfer"]["selective_exchange"]["A_simultaneous_99"] for r in records]
        s["tagged_control_all_link_A_envelope"] = [min(x[0] for x in planted), max(x[1] for x in planted)]
        s["native_transported_counts"] = int(sum(np.asarray(r["joint_tag_transfer"]["native"]["counts"])[:, :, :, 0, 1].sum()
                                                 for r in records))
        s["clock_four_firings"] = [min(a[-1]["angle_99"][0] for a in clock.values()), max(a[-1]["angle_99"][1] for a in clock.values())]
        followup = tilted_screens(pairs, positions, seed + 100)
        s["tilted_screens"] = followup["summary"]
        labs.append({"seed": seed, "links": records, "mirror_pair_clock": clock,
                     "tilted_screens": {"seed": followup["seed"], "records": followup["records"]}})
        summaries.append(s)
    return {"row": 25, "source": "registered native cell, Q_p=0", "shots_per_setting": SHOTS, "seeds": SEEDS,
            "confidence": .99, "comparison_budget": FAMILY, "ordinary_booking_aa_bb": ["plus", "plus"],
            "count_layout": ["direction +,-", "held axial spin +,-", "AB-minus bit word",
                             "source spin +,0,-,other sector", "receiver return,changed,other sector"],
            "transfer_layout": ["direction +,-", "held axial spin +,-", "AB minus", "source sector", "receiver sector"],
            "encoding": "little-endian uint32 words, zlib/base64", "labs": labs, "summary": summaries}

