"""Recover scalar rest gaps from two moving Fourier modes and independent shared-clock counts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.candidate import CONTRAST_RANGE, seam_kraus
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser.clock_bridge import follow_bits, phase_probe
from model.experiments.mamenas_visser.field_clock import EDGE, PHASE_SHOTS
from model.experiments.seam_program.clocked_apparatus import patches
from model.experiments.seam_program.clocked_pins import verify_sources
from model.experiments.seam_program.clocked_run import HERE as PROGRAM, step_columns
from model.experiments.seam_program.compiler import Compiler

HERE = Path(__file__).resolve().parent
CLOCK_FILE = HERE.parents[2] / "mamenas_visser/clock_records.json"
FILE = HERE / "results.json"
SEEDS = (473321, 473323)
SIZES = (64, 128)
FIELD_SHOTS = 2**24
BOOKING_SHOTS = 2**27
MAX_BANKS = 1024
ALPHA = 0.01 / MAX_BANKS
# Public lot names carry no mass, phase or sign into the dispersion decoder.
LOTS = {"A": 1, "B": 0, "C": 2, "D": -1}
FIT_MODES = ((1, 0, 0), (2, 0, 0))
HELD_MODE = (1, -1, 0)
HELD_3D_MODE = (0, 1, 2)
HIGGS_GEV = 125.13
HIGGS_SIGMA_GEV = 0.11
HIGGS_LISTING = "https://pdg.lbl.gov/2026/listings/rpp2026-list-higgs-boson.pdf"
HIGGS_REVIEW = "https://pdg.lbl.gov/2026/reviews/rpp2026-rev-higgs-boson.pdf"
EQUAL = np.ones(8) / np.sqrt(8)
COIN = 2 * np.outer(EQUAL, EQUAL) - np.eye(8)


def period(angles):
    """Fourier block of the supplied reflection followed by the four flip-flop shifts."""
    shift = np.zeros((8, 8), dtype=complex)
    for axis, angle in enumerate(angles):
        a, b = 2 * axis, 2 * axis + 1
        shift[a, b] = np.exp(1j * angle)
        shift[b, a] = np.exp(-1j * angle)
    return shift @ COIN


def check_compiler():
    """Check full low-dimensional columns on the enrolled native Interval Echo fixture."""
    verify_sources()
    spec = json.loads((PROGRAM / "clocked_protocol.json").read_text())["fixture"]
    _, data, _, _, _ = patches(spec["level"])
    compiler = Compiler(data, spec["marker"], spec["shape"])
    word = compiler.build("nominal")
    gate_error = step_columns(compiler, word)
    actual = compiler.columns(word)[compiler.slots]
    shape = np.asarray(spec["shape"])
    sites = np.asarray(list(np.ndindex(*shape)))
    largest = 0.0
    for indices in sites:
        angles = 2 * np.pi * indices / shape
        packet = np.exp(1j * (sites @ angles)) / np.sqrt(len(sites))
        embedding = np.kron(packet[:, None], np.eye(8))
        largest = max(largest, float(np.max(abs(actual @ embedding - embedding @ period(angles)))))
    if largest > 1e-10:
        raise ValueError("The experiment's Fourier block disagrees with the compiled slot word")
    return {"shape": shape.tolist(), "fourier_blocks": len(sites), "slots": len(compiler.slots),
            "full_word_error_norm": float(gate_error), "largest_fourier_column_error": largest}


def probability_interval(yes, trials):
    """Two-sided Clopper–Pearson interval, also at deterministic endpoints."""
    low = 0.0 if yes == 0 else beta.ppf(ALPHA / 2, yes, trials - yes + 1)
    high = 1.0 if yes == trials else beta.isf(ALPHA / 2, yes + 1, trials - yes)
    return np.array([low, high])


def bernoulli(rng, chance, trials=FIELD_SHOTS):
    # Remove only floating-point gate error at the exact 0 and 1 endpoints.
    p = float(np.round(np.clip(chance, 0, 1), 14))
    return {"yes": int(rng.binomial(trials, p)), "trials": trials}


def from_quadratures(readings):
    x, y = [2 * b["yes"] / b["trials"] - 1 for b in readings]
    angle = float(np.arctan2(y, x))
    # The rectangular simultaneous confidence set is contained in this disk.
    radius = np.hypot(*[
        2 * np.max(abs(probability_interval(b["yes"], b["trials"]) - b["yes"] / b["trials"]))
        for b in readings])
    norm = np.hypot(x, y)
    if radius >= norm:
        raise ValueError("Readings do not resolve an angle")
    allowance = np.arcsin(radius / norm)
    return angle, np.array([angle - allowance, angle + allowance])


def tape(clock):
    bits = clock["traveller_accepted_bits"]
    stops = [index for index, bit in enumerate(bits, 1) if bit]
    if len(stops) != clock["public_reunion"]["traveller"] or len(stops) < 10:
        raise ValueError("The source clock tape does not enroll all the declared stops")
    return {"interval_echo_seed": clock["interval_echo_seed"], "bits": bits,
            "opportunities_at_accepted_ticks_1_to_10": stops[:10]}


def prefix_at(record, tick):
    stop = record["opportunities_at_accepted_ticks_1_to_10"][tick - 1]
    return record["bits"][:stop]


def hand(size, splits, rng, record):
    """Book a measured stock once or twice per tick. Read eight accepted ticks in its own frame."""
    target = 2 / (size * splits)
    contrast = brentq(lambda z: phase_probe(EDGE, z)[3] - target, *CONTRAST_RANGE, xtol=1e-14)
    design_phi = contrast**2
    first = rank_one([1., 0., 0.])
    second = rank_one([np.sqrt(1 - design_phi / 2), np.sqrt(design_phi / 2), 0.])
    stocks = overlap_records(first, second, rng, BOOKING_SHOTS, alpha=ALPHA)["swap_records"]
    # AA and BB are deterministic under the declared pure stock. P(AB minus) = Phi/4.
    stock_banks = {key: {"yes": b["yes"], "trials": BOOKING_SHOTS} for key, b in stocks.items()}
    minus = stocks["ab"]["no"]
    phi = 4 * minus / BOOKING_SHOTS
    phi_interval = 4 * probability_interval(minus, BOOKING_SHOTS)
    _, _, detectors, step = phase_probe(EDGE, np.sqrt(phi))
    bits = [bit for bit in prefix_at(record, 8) for _ in range(splits)]
    readings = follow_bits(seam_kraus(EDGE, np.sqrt(phi)), bits, detectors[0], detectors, step)
    quadratures = [bernoulli(rng, p, PHASE_SHOTS) for p in readings]
    angle, interval = from_quadratures(quadratures)
    return {
        "services_per_accepted_tick": splits, "stock_plus_banks": stock_banks,
        "stock_pure_minus_relation": "Phi = 4 p_AB_minus",
        "nominal_phi_per_service": design_phi, "frozen_phi_per_service": phi,
        "measured_booked_phi_per_tick": float(splits * phi),
        "stock_phi_per_tick_interval": (splits * phi_interval).tolist(),
        "phase_quadratures_after_8_accepted_ticks": quadratures,
        "chart_time_per_tick": angle / 8, "chart_time_per_tick_interval": (interval / 8).tolist(),
    }


def count_returns(size, spatial, order, ticks, rng, record):
    """Independent conditional shots of the equal-coin return on an enrolled plane wave."""
    k = 2 * np.pi * np.array([*spatial, order]) / size
    step = period(k)
    out = []
    for tick in ticks:
        prefix = prefix_at(record, tick)
        propagated = np.linalg.matrix_power(step, 2 * sum(prefix)) @ EQUAL
        out.append({"ticks": tick, "public_opportunity": len(prefix),
                    **bernoulli(rng, abs(np.vdot(EQUAL, propagated))**2)})
    return out


def infer_phase(banks):
    """Recover a per-period magnitude on the specified mobile band, with explicit alias checks."""
    valid = np.array([0., np.pi / 4])
    for b in banks:
        periods = 2 * b["ticks"]
        if periods * valid[1] > np.pi / 2 + 1e-12:
            raise ValueError("A previous reading did not resolve the next cosine branch")
        prob = probability_interval(b["yes"], b["trials"])
        current = np.arccos(np.sqrt(prob[::-1])) / periods
        valid = np.array([max(current[0], valid[0]), min(current[1], valid[1])])
        if valid[0] > valid[1]:
            raise ValueError("The return readings have no common phase on the enrolled band")
    point = np.arccos(np.sqrt(b["yes"] / b["trials"])) / periods
    return float(np.clip(point, *valid)), valid


def spatial_symbol(size, mode):
    return float(4 * np.sum(np.sin(np.pi * np.asarray(mode) / size)**2))


def phase_symbol(phase):
    return 4 * np.sin(phase / 2)**2


def inverse_symbol(value):
    return 2 * np.arcsin(np.sqrt(np.maximum(0., value)) / 2)


def line_fit(size, training):
    x1, x2 = [spatial_symbol(size, k) for k in FIT_MODES]
    y1, y2 = [phase_symbol(np.r_[p, interval]) for p, interval in training]
    slope = (y2[0] - y1[0]) / (x2 - x1)
    slo, shi = (y2[1:] - y1[2:0:-1]) / (x2 - x1)
    intercept = (x2 * y1[0] - x1 * y2[0]) / (x2 - x1)
    blo, bhi = (x2 * y1[1:] - x1 * y2[2:0:-1]) / (x2 - x1)
    if slo <= 0 or bhi < 0:
        raise ValueError("Counts exclude a nonnegative rest intercept or a positive spatial slope")
    return {"slope": float(slope), "slope_interval": [float(slo), float(shi)],
            "signed_intercept": float(intercept), "signed_intercept_interval": [float(blo), float(bhi)]}


def gap_in_chart(size, line, clock):
    delta = clock["chart_time_per_tick"]
    dlo, dhi = clock["chart_time_per_tick_interval"]
    slope = line["slope"]
    slo, shi = line["slope_interval"]
    phase = inverse_symbol(line["signed_intercept"])
    plo, phi = inverse_symbol(np.array(line["signed_intercept_interval"]))
    # One tick executes two periods. One spatial cell has width 1/size.
    return {
        "omega0": float(2 * phase / delta),
        "omega0_interval": [float(2 * plo / dhi), float(2 * phi / dlo)],
        "speed": float(2 * np.sqrt(slope) / (size * delta)),
        "speed_interval": [float(2 * np.sqrt(slo) / (size * dhi)), float(2 * np.sqrt(shi) / (size * dlo))],
        "mass_hbar_1": float(phase * delta * size**2 / (2 * slope)),
        "mass_interval": [float(plo * dlo * size**2 / (2 * shi)), float(phi * dhi * size**2 / (2 * slo))],
    }


def intersects(a, b):
    return bool(max(a[0], b[0]) <= min(a[1], b[1]))


def cosine_squared_range(a, b):
    values = [np.cos(a)**2, np.cos(b)**2]
    for k in range(int(np.ceil(2 * a / np.pi)), int(np.floor(2 * b / np.pi)) + 1):
        values.append(float(k % 2 == 0))
    return [float(min(values)), float(max(values))]


def held_off_axis(size, line, mode, bank):
    x = spatial_symbol(size, mode)
    limits = np.array(line["slope_interval"]) * x + line["signed_intercept_interval"]
    phase = inverse_symbol(limits)
    forecast = cosine_squared_range(*(2 * bank["ticks"] * phase))
    measured = probability_interval(bank["yes"], bank["trials"])
    return {"mode": list(mode), "bank": bank, "predicted_probability_interval": forecast,
            "held_probability_interval": measured.tolist(), "compatible": intersects(forecast, measured)}


def read_order(rng, size, order):
    """Hadamard quadratures for a translation by one eighth of the private circumference."""
    packet = np.exp(2j * np.pi * order * np.arange(size) / size) / np.sqrt(size)
    coherence = np.vdot(packet, np.roll(packet, -(size // 8)))
    banks = [bernoulli(rng, (1 + value) / 2) for value in (coherence.real, coherence.imag)]
    angle, ci = from_quadratures(banks)
    admitted = [s for s in range(-3, 4) if ci[0] <= np.pi * s / 4 <= ci[1]]
    return {"quadratures": banks, "angle": angle, "angle_interval": ci.tolist(),
            "admitted_in_enrolled_range_minus3_to3": admitted}


def measure_lot(size, order, rng, extra_rng, clocks, record):
    times = [1, 2, 4] if size == 64 else [1, 2, 4, 8]
    training = [count_returns(size, k, order, times, rng, record) for k in FIT_MODES]
    line = line_fit(size, [infer_phase(x) for x in training])
    stop = 5 * size // 64
    rest = count_returns(size, (0, 0, 0), order, times + [stop], rng, record)
    rest_phase, rest_ci = infer_phase(rest)
    fitted_ci = inverse_symbol(np.array(line["signed_intercept_interval"]))
    off = count_returns(size, HELD_MODE, order, [stop], rng, record)[0]
    out_of_plane = count_returns(size, HELD_3D_MODE, order, [stop], extra_rng, record)[0]
    results = {}
    for name, clock in clocks.items():
        chart = gap_in_chart(size, line, clock)
        d = clock["chart_time_per_tick"]
        dlo, dhi = clock["chart_time_per_tick_interval"]
        chart["held_zero_momentum_omega0"] = float(2 * rest_phase / d)
        chart["held_zero_momentum_interval"] = [float(2 * rest_ci[0] / dhi), float(2 * rest_ci[1] / dlo)]
        results[name] = chart
    return {"training_banks_by_momentum": training, "dispersion_fit": line, "by_hand": results,
            "held_rest_banks": rest, "rest_phase_intervals_agree": intersects(rest_ci, fitted_ci),
            "held_off_axis": held_off_axis(size, line, HELD_MODE, off),
            "held_out_of_plane": held_off_axis(size, line, HELD_3D_MODE, out_of_plane),
            "held_private_translation": read_order(rng, size, order)}


def calibrate(lots):
    """Anchor lot A's moving fit. The common hand and propagation coefficient cancel in ratios."""
    anchor = lots["A"]["dispersion_fit"]
    a = inverse_symbol(anchor["signed_intercept"])
    alo, ahi = inverse_symbol(np.array(anchor["signed_intercept_interval"]))
    if alo <= 0:
        raise ValueError("The proposed massive reference is unresolved")
    comparisons = {}
    for name in ("B", "C", "D"):
        phase, limits = infer_phase(lots[name]["held_rest_banks"])
        ratio = phase / a
        lower, upper = limits / np.array([ahi, alo])
        comparisons[name] = {
            "held_rest_energy_ratio": float(ratio), "counting_ratio_interval": [float(lower), float(upper)],
            "conditional_GeV": float(HIGGS_GEV * ratio),
            "counting_interval_GeV_at_central_anchor": [float(HIGGS_GEV * lower), float(HIGGS_GEV * upper)],
            "one_anchor_sigma_scale_GeV": float(HIGGS_SIGMA_GEV * ratio),
            "envelope_GeV_for_one_sigma_anchor_range":
                [float((HIGGS_GEV - HIGGS_SIGMA_GEV) * lower), float((HIGGS_GEV + HIGGS_SIGMA_GEV) * upper)],
        }
    return comparisons


def native_null(rng):
    """Two disjoint receiver ports, with a local isotropic source impulse and adaptive native service."""
    from ..__main__ import PATH, READOUTS, advance, initial
    from model.experiments.mamenas_visser.__main__ import overlap_records

    rows = {}
    for source in ("isotropic_off", "isotropic_pure"):
        ports = initial(source)
        banks = []
        for n in range(3):
            far = READOUTS["far"]
            data = overlap_records(ports[far[0]], ports[far[1]], rng, FIELD_SHOTS, alpha=ALPHA)
            banks.append({"tick": n, "plus_banks": {key: {"yes": b["yes"], "trials": FIELD_SHOTS}
                                                    for key, b in data["swap_records"].items()},
                          "phi": data["phi_estimate"], "phi_interval": data["phi_interval"]})
            if n < 2:
                a, b = PATH[n]
                booking = overlap_records(ports[a], ports[b], rng, FIELD_SHOTS, alpha=ALPHA)
                banks[-1]["next_booking_plus"] = {key: {"yes": bank["yes"], "trials": FIELD_SHOTS}
                                                  for key, bank in booking["swap_records"].items()}
                banks[-1]["next_frozen_phi"] = booking["phi_estimate"]
                advance(ports, (a, b), booking["phi_estimate"], 0.0)
        rows[source] = banks
    return rows


def bank_count(tree):
    if isinstance(tree, dict):
        return int("yes" in tree and "trials" in tree) + sum(bank_count(v) for v in tree.values())
    if isinstance(tree, (tuple, list)):
        return sum(bank_count(v) for v in tree)
    return 0


def run():
    clocks = json.loads(CLOCK_FILE.read_text())["specimens"]
    labs = []
    for seed, source_clock in zip(SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        extra_rng = np.random.default_rng([seed, 317])
        record = tape(source_clock)
        reads = {}
        for size in SIZES:
            clocks_for_mesh = {name: hand(size, split, rng, record) for name, split in (("one", 1), ("two", 2))}
            lots = {name: measure_lot(size, order, rng, extra_rng, clocks_for_mesh, record)
                    for name, order in LOTS.items()}
            reads[str(size)] = {"clocks": clocks_for_mesh, "lots": lots, "higgs_scale_scenario": calibrate(lots)}
        labs.append({"seed": seed, "clock_tape": record, "meshes": reads, "native_null": native_null(rng)})
    banks = bank_count(labs)
    if banks > MAX_BANKS:
        raise AssertionError("Familywise confidence allocation exceeded")
    return {"schema": "oph.mv.supplied_scalar_dispersion_mass.v1", "source_and_clock": "Interval Echo periodic equal-coin packet and accepted bit tape, two field words per positive bit, one phase radian per chart time unit", "mesh_sizes": SIZES,
            "clock_edge": EDGE, "fit_spatial_momenta": FIT_MODES, "held_momenta": [HELD_MODE, HELD_3D_MODE],
            "field_shots_per_bank": FIELD_SHOTS, "conditional_denominator": "successfully prepared specified plane wave and an enrolled source transcript reaching ten ticks",
            "phase_band_per_period": [0.0, np.pi / 4], "independent_binomial_or_swap_banks": banks,
            "familywise_alpha": 0.01, "max_banks": MAX_BANKS, "compiler_check": check_compiler(),
            "conditional_physical_input": {
                "edition": "PDG 2026", "H_mass_GeV": HIGGS_GEV, "H_reported_error_GeV": HIGGS_SIGMA_GEV,
                "listing": HIGGS_LISTING, "gauge_representation_reference": HIGGS_REVIEW,
                "anchor": "Lot A moving-mode rest intercept assigned H for this comparison only",
                "held_comparisons": "Separate zero-momentum counts, divided by the anchor phase on the same chart",
                "gauge_readout": "Private cyclic translations only. Electroweak doublet action and couplings unmeasured.",
            }, "labs": labs, "source_orders_opened_after_fit": LOTS}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--output", type=Path)
    group.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.check:
        # The small real- vs Fourier-space compilation errors may vary with the BLAS library.
        saved, fresh = json.loads(FILE.read_text()), json.loads(text)
        for key in ("full_word_error_norm", "largest_fourier_column_error"):
            if not 0 <= saved["compiler_check"].pop(key) < 1e-10 or not 0 <= fresh["compiler_check"].pop(key) < 1e-10:
                raise SystemExit("Compiled gate does not pass its numerical threshold")
        if saved != fresh:
            raise SystemExit("Scalar mass receipt differs from the replay")
        print("Scalar mass receipt reproduced")
    elif args.output:
        args.output.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
