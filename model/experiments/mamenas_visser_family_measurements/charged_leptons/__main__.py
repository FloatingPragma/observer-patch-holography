"""Fit the moving two-rail modes, then read an independent rest-mode bank."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser import defect_field as field
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser.clock_bridge import SEEDS, projector

RECEIPT = Path(__file__).with_name("results.json")
SEED = 293115
MESHES = (64, 128)
WINDINGS = (1, 2, 3)
SHOTS = 2**30
SIGNS = np.array([1, -1, 0])
# Covers 224 field and 144 momentum signed means across the two labs and meshes.
BANK_LIMIT = 512
ARMS = {"routed_first": (0, True), "onsite_first": (0, False),
        "routed_second": (1, True), "routed_zero_booking": (0, True)}


def coin_at(contrast, sector):
    if contrast == 0:
        # No rotation, in the same embedding; continuous positive-contrast axes supply a frame.
        if not np.allclose(sum(mv.seam_kraus(field.EDGE, 0)), np.eye(6), atol=1e-13):
            raise ArithmeticError("zero booking moved the native register")
        return np.eye(4, dtype=complex), 0.
    gamma, delta = mv.cell_seam_terms(field.EDGE)
    block = slice(3*sector, 3*sector+3)
    h = 1j*contrast*gamma + contrast**2*delta
    levels, axes = np.linalg.eigh(h[block, block])
    vac = axes[:, 1]
    particle = axes[:, [0, 2]]
    operators = mv.seam_kraus(field.EDGE, contrast)
    rotation = operators[sector][block, block]
    if (np.linalg.norm(rotation @ vac-vac) > 1e-12 or
            np.linalg.norm(operators[1-sector][:, block]) > 1e-12):
        raise ArithmeticError("the vacuum reference or the encoded triplet leaks")
    return np.kron(np.eye(2), particle.conj().T @ rotation @ particle), mv.THETA * levels[2]


def stock_booking(rng, size):
    target_s, _ = field.rest_gate(size)
    a, b = np.eye(6)[:2]
    helper = np.sqrt(1 - target_s**2 / 2)*a + target_s/np.sqrt(2)*b
    bank = overlap_records(projector(a), projector(helper), rng, SHOTS)
    # Pure same-stock pairs always read +1. Only the cross-stock minus probability is fitted.
    minus = bank["swap_records"]["ab"]["no"]
    ci = binomtest(minus, SHOTS).proportion_ci(confidence_level=.995)
    return {"design_squared_contrast": target_s**2, "published_squared_contrast": bank["phi_estimate"],
            "pure_stock_squared_contrast_interval": [4*ci.low, 4*ci.high],
            "swap_counts_aa_bb_ab_plus": [bank["swap_records"][s]["yes"] for s in ("aa", "bb", "ab")]}


def preparation_effort(rng):
    rows = {}
    for sector in (0, 1):
        # A common SO(3) frame takes any orthogonal axial/circular pair to this frame.
        axial = np.eye(3)[2]
        circular = (np.eye(3)[0] + 1j*np.eye(3)[1])/np.sqrt(2)
        vectors = [np.pad(x, (3*sector, 3*(1-sector))) for x in (axial, circular)]
        bank = overlap_records(projector(vectors[0]), projector(vectors[1]), rng, SHOTS, alpha=.005)
        rows[str(sector)] = {"raw": bank["raw_phi"], "interval": bank["phi_interval"],
                             "plus_aa_bb_ab": [bank["swap_records"][s]["yes"] for s in ("aa", "bb", "ab")]}
    return rows


def directions(order):
    if order == 0:
        return [(0, 0, 0)]
    return [tuple(int(i == axis)*sign*order for i in range(3)) for axis in range(3) for sign in (-1, 1)]


def momentum_readbacks(rng, size):
    """Interfere a prepared mode with a one-site translate and read the integer winding."""
    lots, magnitudes = [], []
    allowance = np.sqrt(2*np.log(2*BANK_LIMIT/.01)/SHOTS)
    for order in WINDINGS:
        detected = set()
        for k in directions(order):
            source_index = sum(k)
            wave = np.exp(2j*np.pi*source_index*np.arange(size)/size)/np.sqrt(size)
            overlap = np.vdot(wave, np.roll(wave, -1))
            counts = [int(rng.binomial(SHOTS, (1+value)/2)) for value in (overlap.real, overlap.imag)]
            x, y = 2*np.array(counts)/SHOTS-1
            phase = np.arctan2(y, x)
            radius = np.arcsin(np.sqrt(2)*allowance/np.hypot(x, y))
            interval = size*np.array([phase-radius, phase+radius])/(2*np.pi)
            lower, upper = int(np.ceil(interval[0])), int(np.floor(interval[1]))
            if lower != upper:
                raise ArithmeticError("the shift receiver cannot assign a unique principal winding")
            lots.append({"axis": int(np.flatnonzero(k)[0]), "positive_X_Y": counts,
                         "winding_interval": interval.tolist(), "decoded_signed_winding": lower})
            detected.add(abs(lower))
        if len(detected) != 1:
            raise ArithmeticError("the two signs or three axes resolve different magnitude in one lot")
        magnitudes.append(detected.pop())
    if len(set(magnitudes)) != len(WINDINGS) or 0 in magnitudes:
        raise ArithmeticError("the moving lots do not have three distinct nonzero momenta")
    return {"lots": lots, "magnitudes_in_lot_order": magnitudes}


def record(rng, size, coin, routed, order, ticks, *, quadrature="X"):
    """Independent uniformly enrolled directions and local modes with a vacuum reference."""
    probabilities = []
    for k in directions(order):
        forward = field.fourier_step(size, k, coin, routed=routed)
        back = field.fourier_step(size, k, coin, routed=routed, reverse_order=True)
        motion = np.linalg.matrix_power(back @ forward, ticks//2)
        diag = motion.diagonal()
        phase = 1 if quadrature == "X" else -1j
        probabilities.append(np.column_stack((abs(1+phase*diag)**2/4, abs(1-phase*diag)**2/4,
                                              (1-abs(diag)**2)/2)))
    p = np.array(probabilities)
    if p.min() < -2e-12 or np.max(abs(p.sum(axis=-1)-1)) > 2e-12:
        raise ArithmeticError("the vacuum interferometer has an incomplete outcome law")
    p = np.maximum(p.round(13), 0)
    draws = rng.multinomial(SHOTS, p.ravel()/p.sum()).reshape(p.shape)
    return {"draws_by_direction_mode_and_sign": draws.tolist(),
            "computed_signed_mean": np.mean(p @ SIGNS),
            "computed_means_by_internal_mode": np.mean(p @ SIGNS, axis=0).tolist()}


def read_mean(bank, label=None):
    draws = np.array(bank["draws_by_direction_mode_and_sign"])
    if label is not None:
        # Even columns are the lower circular mode in either rail, odd columns its conjugate.
        draws = draws[:, label::2]
    n = draws.sum()
    mean = (draws @ SIGNS).sum()/n
    radius = np.sqrt(2*np.log(2*BANK_LIMIT/.01)/n)
    return mean, max(-1., mean-radius), min(1., mean+radius)


def frequency_squared(bank, duration):
    value, lo, hi = read_mean(bank)
    return np.arccos([value, hi, lo])**2/duration**2


def moving_fit(records, duration, measured_windings):
    # No zero-momentum row enters either the design matrix or the inference.
    x = (2*np.pi*np.array(measured_windings))**2
    design = np.column_stack((np.ones_like(x), x))
    weights = np.linalg.pinv(design)
    data = np.array([frequency_squared(records[str(k)], duration) for k in WINDINGS])
    estimate = weights @ data[:, 0]
    lower = np.maximum(weights, 0) @ data[:, 1] + np.minimum(weights, 0) @ data[:, 2]
    upper = np.maximum(weights, 0) @ data[:, 2] + np.minimum(weights, 0) @ data[:, 1]
    def row(i):
        return {"fit": estimate[i], "interval": [lower[i], upper[i]]}
    result = {"intercept": row(0), "speed_squared": row(1),
              "moving_frequency_squared": data.tolist(),
              "largest_affine_residual": max(abs(design @ estimate-data[:, 0]))}
    if upper[0] >= 0:
        result["rest_frequency_interval"] = [np.sqrt(max(0, lower[0])), np.sqrt(upper[0])]
        if estimate[0] >= 0:
            result["rest_frequency"] = np.sqrt(estimate[0])
    if lower[1] > 0 and lower[0] > 0:
        result["inertial_mass_hbar_one"] = np.sqrt(estimate[0])/estimate[1]
        result["inertial_mass_interval"] = [np.sqrt(lower[0])/upper[1], np.sqrt(upper[0])/lower[1]]
    return result


def axial_dispersion_audit(size, gap, routed):
    """Independent two-tick trace on an axial wave from the anticommuting matrices."""
    dt = 2/size
    k = 2*np.pi*np.array(WINDINGS)
    spatial = 2*k/size if routed else np.zeros_like(k)
    frequency = np.arccos(np.clip(np.cos(2*gap)*np.cos(spatial), -1., 1.))/(2*dt)
    design = np.column_stack((np.ones_like(k), k**2))
    intercept, slope = np.linalg.lstsq(design, frequency**2, rcond=None)[0]
    return {"frequencies": frequency.tolist(), "noiseless_intercept": intercept,
            "noiseless_speed_squared": slope, "intercept_bias_vs_booked_rest_squared": intercept-(gap/dt)**2,
            "slope_bias_vs_continuum": slope-(.25 if routed else 0.)}


def rest_read(banks, duration):
    reads = []
    for q in (0, 1):
        x, *xb = read_mean(banks["X"], q)
        y, *yb = read_mean(banks["Y"], q)
        # The cosine is positive over the declared rest-mode range at this duration.
        if min(xb) <= 0:
            raise ArithmeticError("ambiguous rest phase")
        corners = [np.arctan2(b, a)/duration for a in xb for b in yb]
        reads.append({"signed_frequency": np.arctan2(y, x)/duration, "interval": [min(corners), max(corners)]})
    return reads


def arm(rng, size, name, contrast, bits, measured_windings):
    sector, routed = ARMS[name]
    s = 0. if name == "routed_zero_booking" else contrast
    coin, gap = coin_at(s, sector)
    audit = axial_dispersion_audit(size, gap, routed)
    times = []
    for duration in (.125, .25):
        ticks = int(size*duration/2)
        reached = np.flatnonzero(np.cumsum(bits) == ticks)
        if not reached.size or ticks % 2 or ticks * 2 / size != duration:
            raise ArithmeticError("the local time tape does not reach the paired appointment")
        moving = {str(k): record(rng, size, coin, routed, k, ticks) for k in WINDINGS}
        for k, rate in zip(WINDINGS, audit["frequencies"], strict=True):
            if (duration*rate >= np.pi or
                    abs(moving[str(k)]["computed_signed_mean"] - np.cos(duration*rate)) > 2e-11):
                raise ArithmeticError("the registered steps disagree with the principal axial phase")
        fit = moving_fit(moving, duration, measured_windings)
        held = {h: record(rng, size, coin, routed, 0, ticks, quadrature=h) for h in ("X", "Y")}
        times.append({"chart_time": duration, "accepted_ticks": ticks, "opportunities": int(reached[0])+1,
                      "per_station_booked_squared_mismatch_sum": ticks*s**2,
                      "supplied_axis_translations": 3*ticks if routed else 0,
                      "moving_banks": moving, "moving_fit": fit, "held_rest_banks": held,
                      "held_signed_rest_frequencies": rest_read(held, duration)})
    return {"from_seam_gap_per_chart_time": size*gap/2, "axial_finite_mesh_audit": audit, "appointments": times}


def rounded(obj):
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [rounded(x) for x in obj]
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 10)
    return obj


def run():
    rng = np.random.default_rng(SEED)
    bookings = {str(n): stock_booking(rng, n) for n in MESHES}
    labs = []
    for seed in SEEDS:
        clock = material_replay(federation(0), 3*SCHEDULE, seed=seed)
        bits = [event["tick"] for event in clock["local_events"]]
        if sum(bits) != clock["reunion"]["traveller"]:
            raise ArithmeticError("the elapsed count was not shared at reunion")
        meshes, momentum = {}, {}
        for n in MESHES:
            s = np.sqrt(bookings[str(n)]["published_squared_contrast"])
            winding_rng = np.random.default_rng(np.random.SeedSequence([SEED, seed, n, 41]))
            momentum[str(n)] = momentum_readbacks(winding_rng, n)
            measured = momentum[str(n)]["magnitudes_in_lot_order"]
            meshes[str(n)] = {name: arm(rng, n, name, s, bits, measured) for name in ARMS}
        labs.append({"clock_seed": seed, "bits": bits, "reunion": clock["reunion"],
                     "momentum_receivers": momentum, "meshes": meshes})
    return rounded({"schema": "oph.mamenas_visser.charged_lepton_dispersion.v1", "seed": SEED,
                    "enrollments_per_bank": SHOTS, "common_stock_bookings": bookings,
                    "positive_windings_in_fit": list(WINDINGS), "held_winding": 0,
                    "local_launch_mismatch": preparation_effort(rng), "labs": labs})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--record", type=Path)
    args = parser.parse_args()
    result = run()
    if args.check:
        if json.loads(RECEIPT.read_text()) != result:
            parser.exit(1, "charged-lepton detector records differ\n")
        print("Charged-lepton moving-mode fits, rest banks and controls reproduced.")
    else:
        with args.record.open("x") as out:
            out.write(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
