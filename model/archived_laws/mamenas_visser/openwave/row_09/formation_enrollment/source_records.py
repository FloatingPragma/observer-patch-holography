"""Formation-booked local emissions and matched finite Coulomb-source readings."""

from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from math import comb, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser_formation.reference import operators
from ...clock_readout import angle_read, material_hand
from ...row_02.acquisition import projector
from ...row_20.comparison_green.instrument import meter
from ...row_22.archive_colour_families import measure as archive
from ..current_attachment.__main__ import (
    AGES, CONFIGS, SWAP, bank, configuration_propagation, contact_audit, interval, scale, subtract,
)

EDGE = (0, 1)
BOOKING_SHOTS = 8
SOURCE_SHOTS = 2**28
CLOCK_SHOTS = 2**30
SEEDS = (960131, 960137)
SIGN_EFFECTS = tuple((np.eye(36) + sign * SWAP) / 2 for sign in (1, -1))


def setting_for(negative_count):
    """Use the formation scheduler's pure-stock eight-sign setting, including its cap."""
    if not 0 <= negative_count <= BOOKING_SHOTS:
        raise ValueError("invalid eight-shot negative count")
    return sqrt(min(2, 4 * negative_count / BOOKING_SHOTS))


@cache
def source_frame(sector, negative_count):
    """Generator levels lower, axial, upper in either measured sector."""
    contrast = setting_for(negative_count)
    gamma, delta = law.cell_seam_terms(EDGE)
    frame_contrast = contrast if negative_count else setting_for(BOOKING_SHOTS)
    generator = -law.THETA * (1j * frame_contrast * gamma + frame_contrast**2 * delta)
    region = slice(3 * sector, 3 * (sector + 1))
    levels, vectors = np.linalg.eigh(generator[region, region])
    frame = np.zeros((6, 3), dtype=complex)
    frame[region] = vectors
    return frame, levels if negative_count else np.zeros(3)


def negative_probability(left, right):
    """An actual crossed SWAP compares independent copies of the two stocks."""
    joint = projector(np.kron(left, right))
    return law.probability(joint, SIGN_EFFECTS[1])


def booking_bank(rng, sector):
    """Record every ordered eight-sign word, including all saturated words."""
    frame, _ = source_frame(sector, BOOKING_SHOTS)
    axial, upper = frame[:, 1], frame[:, 2]
    negative = {
        "AA": negative_probability(upper, upper),
        "BB": negative_probability(axial, axial),
        "AB": negative_probability(upper, axial),
    }
    if max(abs(negative[k] - expected) for k, expected in zip(negative, (0, 0, 0.5), strict=True)) > 1e-12:
        raise ArithmeticError("source-witness self or crossed sign is wrong")
    words = [f"{word:08b}" for word in range(2**BOOKING_SHOTS)]
    draws = {}
    for name, p in negative.items():
        p = max(0.0, p)
        probabilities = [p**word.count("1") * (1 - p)**word.count("0") for word in words]
        draws[name] = bank(rng, probabilities, SOURCE_SHOTS)["draws"]
    counts = [
        sum(draw for word, draw in zip(words, draws["AB"], strict=True) if word.count("1") == k)
        for k in range(BOOKING_SHOTS + 1)
    ]
    lows_highs = [interval(count, SOURCE_SHOTS) for count in counts]
    exact = [comb(BOOKING_SHOTS, k) / 2**BOOKING_SHOTS for k in range(BOOKING_SHOTS + 1)]
    if not all(lo <= p <= hi for (lo, hi), p in zip(lows_highs, exact, strict=True)):
        raise ArithmeticError("eight-shot public booking census missed its law")
    return {
        "word_order": words,
        "negative_probability": negative,
        "independent_witness_counts": draws,
        "raw_negative_count_histogram": counts,
        "negative_count_intervals_99": lows_highs,
        "negative_count_probabilities": exact,
    }


@cache
def _operators(negative_count):
    gamma, delta = law.cell_seam_terms(EDGE)
    s = setting_for(negative_count)
    generator = -law.THETA * (1j * s * gamma + s**2 * delta)
    whole = np.kron(generator, np.eye(6)) + np.kron(np.eye(6), generator)
    local = operators(*EDGE, negative_count, BOOKING_SHOTS)
    native = law.seam_kraus(EDGE, s)
    if not all(np.allclose(left, right, rtol=0, atol=1e-12) for left, right in zip(local, native, strict=True)):
        raise ArithmeticError("formation and candidate disagree on the posted source turn")
    service = law.pair_kraus(local)
    return service, tuple(tuple(k @ effect for k in service) for effect in SIGN_EFFECTS), whole


def _source_panel(sector, negative_count, donor_level, collector_level, *, standard=False):
    frame, levels = source_frame(sector, negative_count)
    opposite, _ = source_frame(1 - sector, negative_count)
    effects = tuple(projector(v) for v in frame.T) + (law.SECTORS[1 - sector],)
    donor = opposite[:, donor_level] if standard else frame[:, donor_level]
    host = frame[:, collector_level]
    initial = projector(np.kron(donor, host))
    service, resolved_branches, generator = _operators(negative_count)
    target = 3 if standard else donor_level
    joined = np.kron(effects[collector_level], effects[target])
    law_records = np.zeros((2, 4, 4))
    received = np.zeros((6, 6), dtype=complex)
    energy_residual = 0.0
    for sign, branch in enumerate(resolved_branches):
        energy_residual = max(energy_residual, max(np.max(abs(generator @ k - k @ generator)) for k in branch))
        output = law.channel(branch, initial)
        for i, one in enumerate(effects):
            for j, two in enumerate(effects):
                law_records[sign, i, j] = law.probability(output, np.kron(one, two))
        _, collected = law.marginals(joined @ output @ joined)
        received += collected
    returned = float(law_records[:, collector_level, target].sum())
    ordinary = law.probability(law.channel(service, initial), joined)
    if abs(law_records.sum() - 1) > 1e-12 or energy_residual > 1e-12:
        raise ArithmeticError("incomplete source table or nonconserved source generator")
    if returned <= 0 or not np.allclose(received / returned, projector(donor), rtol=0, atol=1e-12):
        raise ArithmeticError("source/collector comparison did not retain the actual specimen")
    exact_return = 1.0 if donor_level == collector_level and not standard else 0.5
    if abs(returned - exact_return) > 1e-12:
        raise ArithmeticError("unexpected complete source outcome law")
    return {
        "outcomes": law_records,
        "cooled_donor_level": collector_level,
        "collector_level": target,
        "joined_probability": exact_return,
        "refusal_probability": 1.0 - exact_return,
        "ordinary_joined_probability": float(np.clip(ordinary, 0, 1)),
        "received_density": received / returned,
        "gap": float(levels[donor_level] - levels[collector_level]),
        "total_generator_commutator_max": float(energy_residual),
    }


@cache
def source_instrument(sector, negative_count):
    """Actual guide-compatible upper/axial release, excluding degeneracy."""
    panel = _source_panel(sector, negative_count, 2, 1)
    positive = panel["gap"] > 0
    return {
        **panel,
        "emission_probability": panel["joined_probability"] if positive else 0.0,
        "receiver_density": panel["received_density"] if positive else None,
    }


def _phase_bank(rng, sector, negative_count):
    contrast = setting_for(negative_count)
    reference = None if negative_count else setting_for(BOOKING_SHOTS)
    counts = material_hand(EDGE, sector, contrast, 1, rng, CLOCK_SHOTS, reference_contrast=reference)
    lo, hi = angle_read(counts, 16384)
    gap = source_instrument(sector, negative_count)["gap"]
    if not lo <= gap <= hi or bool(negative_count) != (lo > 0):
        raise ArithmeticError("independently booked standing gap is unresolved")
    return {"phase_counts": counts, "gap_interval": [lo, hi]}


def _acquisition(rng, panel):
    counts = bank(rng, panel["outcomes"], SOURCE_SHOTS)["draws"]
    table = np.array(counts).reshape(2, 4, 4)
    n = int(table[:, panel["cooled_donor_level"], panel["collector_level"]].sum())
    band = interval(n, SOURCE_SHOTS)
    if not band[0] <= panel["joined_probability"] <= band[1]:
        raise ArithmeticError("joint source readings missed the transfer law")
    return {key: value for key, value in panel.items() if key not in ("outcomes", "received_density", "receiver_density")} | {
        "counts": table.tolist(),
        "joined_99": band,
        "original_starts": SOURCE_SHOTS,
        "unjoined_count": SOURCE_SHOTS - n,
    }


def _append_readout(rng, panel, probabilities):
    """Append the measured outcome to each original source sign independently."""
    refused = panel["outcomes"].copy()
    joined = refused[:, panel["cooled_donor_level"], panel["collector_level"]].copy()
    refused[:, panel["cooled_donor_level"], panel["collector_level"]] = 0
    probabilities = np.asarray(probabilities)
    law_row = np.r_[refused.ravel(), np.outer(joined, probabilities).ravel()]
    record = bank(rng, law_row, CLOCK_SHOTS)
    counts = np.asarray(record["draws"][refused.size:]).reshape(2, len(probabilities)).sum(axis=0)
    n = int(counts.sum())
    return record["draws"], [interval(int(count), n) for count in counts]


def _field_arm(rng, sector, panel, *, standard=False):
    # The cooled donor remains at port 0. Words describe sites in its sector,
    # against an opposite-sector medium. Only the independent standard differs.
    arm = "standard" if standard else "host"
    configurations, _ = configuration_propagation(arm)
    tag_one = [[int((v in word) == bool(sector)) for v in range(12)] for word in CONFIGS]
    marker_means = configurations @ np.array(tag_one)
    raw = {}
    for a, b in cell().seams:
        edge = (a, b)
        unmarked, marked = meter(edge)
        dark = float(marked[0, 1] - unmarked[0, 1])
        if dark <= 0:
            raise ArithmeticError("signed current has no calibrated clock reader")
        calibrated = [bank(rng, stock[0], CLOCK_SHOTS)["draws"] for stock in (unmarked, marked)]
        gain = subtract(*(interval(stock[1], CLOCK_SHOTS) for stock in reversed(calibrated)))
        if gain[0] <= 0:
            raise ArithmeticError("native clock gain did not resolve")
        end_counts, end_intervals = zip(*[
            _append_readout(rng, panel, unmarked[0] + marker_means[v] * (marked[0] - unmarked[0]))
            for v in edge
        ], strict=True)
        fwd = sum(p / 2 for tags, p in zip(tag_one, configurations, strict=True) if tags[a] > tags[b])
        back = sum(p / 2 for tags, p in zip(tag_one, configurations, strict=True) if tags[a] < tags[b])
        crossing_counts, crossing_bounds = _append_readout(rng, panel, [fwd, back, 1 - fwd - back])
        raw[f"{a}/{b}"] = {
            "clock_calibration_counts": calibrated,
            "clock_gain_interval": gain,
            "clock_endpoint_counts": end_counts,
            "clock_dark_difference_interval": subtract(end_intervals[0][1], end_intervals[1][1]),
            "crossing_counts": crossing_counts,
            "current_interval": subtract(crossing_bounds[0], crossing_bounds[1]),
            "stationary_forecast_before_age_correction": float(marker_means[a] - marker_means[b]),
        }
    return raw


def _field_comparisons(rng, sector, negative_count):
    panels = {
        "source": source_instrument(sector, negative_count),
        "host": _source_panel(sector, negative_count, 1, 1),
        "standard": _source_panel(sector, negative_count, 2, 1, standard=True),
    }
    tags = [law.probability(panel["received_density"], law.SECTORS[1]) for panel in panels.values()]
    if not np.allclose(tags, [sector, sector, 1 - sector], rtol=0, atol=1e-12):
        raise ArithmeticError("compared source, host and standard tags do not match their retained records")
    reads = {name: _field_arm(rng, sector, panel, standard=name == "standard") for name, panel in panels.items()}
    steps_per_edge = AGES / len(cell().seams)
    reduce = {}
    for name in ("source", "standard"):
        arm = {}
        for key, host in reads["host"].items():
            other = reads[name][key]
            native_current = scale(subtract(other["current_interval"], host["current_interval"]), steps_per_edge)
            other_drops = [x / g for x in other["clock_dark_difference_interval"] for g in other["clock_gain_interval"]]
            host_drops = [x / g for x in host["clock_dark_difference_interval"] for g in host["clock_gain_interval"]]
            clock_drop = scale(subtract([min(other_drops), max(other_drops)], [min(host_drops), max(host_drops)]),
                               steps_per_edge / 2)
            forecast = (other["stationary_forecast_before_age_correction"]
                        - host["stationary_forecast_before_age_correction"]) * steps_per_edge / 2
            if not all(lo <= forecast <= hi for lo, hi in (native_current, clock_drop)):
                raise ArithmeticError("finite source/current receiver comparison missed")
            arm[key] = {"integrated_current_interval": native_current, "clock_voltage_interval": clock_drop,
                        "finite_forecast": forecast}
        reduce[name] = arm
    remote = reduce["standard"]["4/5"]
    potential = remote["finite_forecast"]
    if potential == 0 or any(lo <= 0 <= hi for lo, hi in (remote["integrated_current_interval"], remote["clock_voltage_interval"])):
        raise ArithmeticError("opposite-sector reference failed to resolve on the held remote edge")
    return {"raw": reads, "differences": reduce, "held_standard_forecast": potential}


def archive_record():
    """Bind every dated posting to the independently verified center excerpt."""
    run = json.loads(archive.RUN.read_bytes())["archive"]
    receipt_bytes = archive.RECEIPT.read_bytes()
    receipt = json.loads(decompress(receipt_bytes))
    archive.verify_excerpt(receipt["excerpts"], run, receipt["source"])
    center = receipt["excerpts"][0]
    raw = bytes.fromhex(center["banks_hex"])
    stride = len(law.LABELLING) + len(center["gateways"])
    column = list(law.LABELLING).index(EDGE)
    if stride != 33 or len(raw) != 1000 * stride:
        raise ArithmeticError("center bank layout changed")
    posting = raw[column::stride]
    counts = [mask.bit_count() for mask in posting]
    return {
        "source": receipt["source"],
        "receipt_sha256": sha256(receipt_bytes).hexdigest(),
        "center_bank_sha256": sha256(raw).hexdigest(),
        "edge_masks_sha256": sha256(posting).hexdigest(),
        "center_owner": center["owner"],
        "center_reported_row": center["reported_row"],
        "edge": list(EDGE),
        "edge_column": column,
        "stride": stride,
        "first_sweep": 1,
        "last_sweep": len(posting),
        "edge_masks_hex": posting.hex(),
        "raw_negative_counts": counts,
        "negative_count_histogram": [counts.count(k) for k in range(BOOKING_SHOTS + 1)],
    }


def source_records():
    """Two independent simulated stations, both sectors, all signs and source levels."""
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        sectors = []
        for sector in range(2):
            bookings = booking_bank(rng, sector)
            settings = []
            for k in range(5):
                panels = [
                    _acquisition(rng, _source_panel(sector, k, i, j))
                    for i in range(3) for j in range(3)
                ]
                settings.append({
                    "posted_squared_contrast": setting_for(k)**2,
                    "raw_negative_counts": [k] if k < 4 else list(range(4, BOOKING_SHOTS + 1)),
                    "level_panel_order": [f"{i}/{j}" for i in range(3) for j in range(3)],
                    "joint_source_level_panels": panels,
                    "standing_gap": _phase_bank(rng, sector, k),
                    "guide_admission_probability": source_instrument(sector, k)["emission_probability"],
                    "finite_Coulomb_comparisons": _field_comparisons(rng, sector, k) if k else None,
                })
            sectors.append({"sector": sector, "bookings": bookings, "settings": settings})
        labs.append({"seed": seed, "sectors": sectors})
    return {"stations": labs, "all_input_current_effect_audit": contact_audit()}
