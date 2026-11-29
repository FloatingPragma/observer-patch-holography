"""Read energy, momentum and travelled distance on the same internal polarization code."""

import argparse
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication import (
    __main__ as archive,
)
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from . import instrument as m
from . import live

HERE = Path(__file__).resolve().parent
SOURCES = archive.HERE / "bookings.json"
CLOCKS = rest.HERE / "results.json"
SEEDS = (114817, 114833)
RETURN_RADIUS = np.sqrt(2 * m.N) * m.RADIUS
WINDING_RADIUS = m.N * m.RADIUS / np.sqrt(2)
ZERO_UPPER = float(-np.expm1(np.log(0.01 / (2 * m.LIMIT)) / m.SHOTS))


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return round(float(value), 11)
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exposure(bits, stops):
    accepted = [i for i, b in enumerate(bits, 1) if b]
    return {t: accepted[t - 1] for t in stops}


def pulse_read(bank, step, arm, detailed):
    rows = []
    for site, h in ((0, 0), (2, 1)):
        for t in (1, 2, 3, 5) if detailed else (1, 3):
            # On a sharp localized pulse the classical recorded shift and its
            # coherent partner have identical position/tag laws at all stops.
            source = np.eye(2 * m.N)[:, 2 * site + h]
            rho = m.output_word(step, t, arm == "classical", source)
            counts = bank.counts([*2 * rho.diagonal()[1:].real, 0, 0])
            rows.append(
                {
                    "site": site,
                    "spin": m.SIGNS[h],
                    "time": t,
                    "joint_site_spin_empty_multiple": counts,
                }
            )
    return rows


def temporal_banks(bank, step, arm, detailed):
    rows = []
    for h, w in product(range(2), ((0, 1, -1, 2, -2) if detailed else (0, 2))):
        spin = np.eye(2)[h]
        source = m.winding(w, spin)
        response = {}
        for t in (1, 2, 3, 5) if detailed else (1, 3):
            response[t] = m.timing(
                bank, m.output_word(step, t, arm == "classical", source), w, spin
            )
        rows.append({"spin": m.SIGNS[h], "winding": w, "local_ternary_XY": response})
    return rows


def spatial_banks(bank, step, arm, detailed):
    rows = []
    for h, w in product(range(2), ((0, 1, -1, 2, -2) if detailed else (0, 2))):
        spin = np.eye(2)[h]
        source = m.winding(w, spin)
        times = (0, 1, 3) if detailed else (0,)
        for t in times:
            rho = m.output_word(step, t, arm == "classical", source)
            outcomes = m.pair_signs(bank, rho, spin)
            rows.append(
                {
                    "time": t,
                    "spin": m.SIGNS[h],
                    "winding": w,
                    "adjacent_XX_XY": outcomes,
                }
            )
    return rows


def interval_quotient(numer, denom):
    if denom[0] <= 0:
        raise ArithmeticError("Momentum calibration crosses zero")
    vals = [a / b for a, b in product(numer, denom)]
    return min(vals), max(vals)


def estimate_gap(standing, returns, spatial, calibration_radius):
    # The real-input rest eigenbranch resolves the five-tick phase winding
    # against an independently measured one-tick result.
    disks = [
        m.phase_disk(
            m.measured_return(standing[t]), RETURN_RADIUS + t * calibration_radius
        )
        for t in (1, 5)
    ]
    if None in disks:
        return {"refused": "unresolved rest phase"}
    one, short_radius = disks[0]
    five, long_radius = disks[1]
    branches = [
        (-five + 2 * np.pi * j) / 5
        for j in range(-3, 4)
        if abs((-five + 2 * np.pi * j) / 5 + one) <= short_radius + long_radius / 5
    ]
    if len(branches) != 1:
        return {"refused": "ambiguous rest phase"}
    width = long_radius / 5
    rest_interval = [branches[0] - width, branches[0] + width]

    # The known finite rotations incur at most the local phase-calibration error
    # per tick in operator norm. Calibration momenta are read from separate stocks.
    def observed_cos(w):
        value = sum(returns[h, w, 1].real for h in m.SIGNS) / 2
        err = np.sqrt(m.N) * m.RADIUS + calibration_radius
        return value - err, value + err

    def observed_p(w):
        v = sum(spatial[h, w, 0].real for h in m.SIGNS) / 2
        return v - m.N * m.RADIUS / 2, v + m.N * m.RADIUS / 2

    cos_gap = interval_quotient(observed_cos(1), observed_p(1))
    if cos_gap[1] < -1 or cos_gap[0] > 1:
        return {"refused": "moving pole incompatible with real gap"}
    fitted = [np.arccos(np.clip(x, -1, 1)) for x in cos_gap[::-1]]
    predicted = [a * b for a, b in product(cos_gap, observed_p(2))]
    measured = observed_cos(2)
    return {
        "standing_signed_gap": branches[0],
        "standing_interval": rest_interval,
        "moving_gap_interval": fitted,
        "held_cos_predicted": [min(predicted), max(predicted)],
        "held_cos_measured": measured,
        "held_agrees": max(min(predicted), measured[0])
        <= min(max(predicted), measured[1]),
    }


def read_ring(bank, row, ports, detailed):
    turns, active = m.material(row, ports)
    calibration_counts, phase, cal_err = m.local_calibration(bank, turns)
    raw = {"calibration_XY": calibration_counts, "arms": {}}
    result = {
        "fired": active,
        "local_frequencies": phase,
        "calibration_radius": cal_err,
        "arms": {},
    }
    for arm in m.ARMS if detailed else ("native",):
        step = m.coherent_word(turns, phase, arm)
        pulses = pulse_read(bank, step, arm, detailed)
        clock = temporal_banks(bank, step, arm, detailed)
        pairs = spatial_banks(bank, step, arm, detailed)
        returns = {
            (r["spin"], r["winding"], t): m.measured_return(hist)
            for r in clock
            for t, hist in r["local_ternary_XY"].items()
        }
        translation = {
            (r["spin"], r["winding"], r["time"]): m.measured_translation(
                r["adjacent_XX_XY"]
            )
            for r in pairs
        }
        data = {"pulses": pulses, "clocks": clock, "wavelengths": pairs}
        native_prediction_errors = []
        shift_prediction_errors = []
        deltas = []
        for (h, w, t), z in returns.items():
            if arm == "native":
                forecast = np.mean(np.exp(-1j * h * np.asarray(phase) * t))
                native_prediction_errors.append(
                    abs(forecast - z) / (RETURN_RADIUS + t * cal_err)
                )
            if arm in ("native", "shift", "compensated"):
                shift = 0 if arm == "native" else h
                forecast = returns[h, 0, t] * np.exp(-2j * np.pi * w * shift * t / m.N)
                shift_prediction_errors.append(abs(forecast - z) / (2 * RETURN_RADIUS))
            if w == 2 and t == 1:
                a, b = [m.phase_disk(v, RETURN_RADIUS) for v in (z, returns[h, 0, t])]
                if a is None or b is None:
                    deltas.append({"spin": h, "refused": "unresolved phase"})
                else:
                    shift = -np.angle(z * returns[h, 0, t].conjugate())
                    deltas.append(
                        {
                            "spin": h,
                            "value": shift,
                            "interval": [shift - a[1] - b[1], shift + a[1] + b[1]],
                        }
                    )
        positions = []
        for obs in pulses:
            site, sign, t = obs["site"], obs["spin"], obs["time"]
            counts = np.asarray(
                obs["joint_site_spin_empty_multiple"][: 2 * m.N]
            ).reshape(m.N, 2)
            far = (site + sign * t) % m.N
            positions.append(
                {
                    "site": site,
                    "spin": sign,
                    "time": t,
                    "home": sum(counts[site]) / m.SHOTS,
                    "addressed_sign": counts[far, m.SIGNS.index(sign)] / m.SHOTS,
                    "other_site": (counts.sum() - counts[site].sum()) / m.SHOTS,
                }
            )
        initial_phases = [
            abs(np.angle(v * np.exp(-2j * np.pi * w / m.N)))
            for (h, w, t), v in translation.items()
            if t == 0
        ]
        item = {
            "winding2_energy_change": deltas,
            "positions": positions,
            "worst_launch_winding_error_radians": max(initial_phases),
            "winding_moduli_at_one": [
                abs(v) for (_, w, t), v in translation.items() if w == 2 and t == 1
            ],
        }
        if native_prediction_errors:
            item["scheduled_local_spectrum"] = {
                "checks": len(native_prediction_errors),
                "max_error_in_bounds": max(native_prediction_errors),
            }
        if shift_prediction_errors:
            item["winding_covariance"] = {
                "checks": len(shift_prediction_errors),
                "max_error_in_bounds": max(shift_prediction_errors),
            }
        if arm in ("compensated", "gapped"):
            x = m.winding(0, m.EQUAL)
            standing = {
                t: m.timing(bank, m.output_word(step, t, False, x), 0, m.EQUAL)
                for t in (1, 5)
            }
            data["x_spin_rest"] = standing
            item["mass_in_seam_word_units"] = estimate_gap(
                standing, returns, translation, cal_err
            )
        result["arms"][arm] = item
        raw["arms"][arm] = data
    return raw, result


def run(stock, clocks):
    chosen = m.select(stock["cells"])
    first = {
        lev: next(root for level, root, entry in chosen if level == lev and entry)
        for lev in (12, 13)
    }
    refusals = [[level, root] for level, root, entry in chosen if entry is None]
    banks = [m.Bank(seed) for seed in SEEDS]
    rows, raw = [], []
    for level, root, entry in chosen:
        if entry is None:
            continue
        cell, center, ports = entry
        detailed = root == first[level]
        key = {
            "level": level,
            "root": root,
            "cell": cell["cell"],
            "center": center,
            "ports": ports,
            "detailed": detailed,
        }
        measured = [read_ring(b, cell, ports, detailed) for b in banks]
        rows.append({**key, "labs": [x[1] for x in measured]})
        raw.append({**key, "labs": [x[0] for x in measured]})
    used = sum(b.functions for b in banks)
    if used >= m.LIMIT:
        raise ArithmeticError("Detector uncertainty budget exceeded")
    measured = {
        "schema": "oph.mv.ring-wave.v1",
        "seeds": SEEDS,
        "starts_per_setting": m.SHOTS,
        "signed_mean_radius": m.RADIUS,
        "complex_return_radius": RETURN_RADIUS,
        "complex_winding_radius": WINDING_RADIUS,
        "zero_count_upper": ZERO_UPPER,
        "bounded_functions": used,
        "budget": m.LIMIT,
        "selection_refusals": [*refusals],
        "source_sha256": sha(SOURCES),
        "clock_sha256": sha(CLOCKS),
        "protocol_sha256": sha(HERE / "PROTOCOL.frozen.txt"),
        "clock_stops": [exposure(bits, (1, 2, 3, 5)) for bits in clocks],
        "rings": rows,
    }
    return clean(measured), clean(raw)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--verify-archive", type=Path)
    args = ap.parse_args()
    stock = json.loads(SOURCES.read_bytes())
    if args.verify_archive and archive.capture(args.verify_archive) != stock:
        raise SystemExit("Sphere addresses or booked words differ from the USB run")
    clocks = json.loads(CLOCKS.read_bytes())["clock_bits"]
    result, raw = run(stock, clocks)
    counts = json.dumps(raw, separators=(",", ":"), allow_nan=False).encode()
    result["histograms_sha256"] = hashlib.sha256(counts).hexdigest()
    bins = HERE / "counts.json.gz"
    receipt = HERE / "results.json"
    if args.check:
        if (
            result != json.loads(receipt.read_bytes())
            or gzip.decompress(bins.read_bytes()) != counts
        ):
            raise SystemExit("Ring winding, localized flight, or clock records differ")
        print(
            "Both observers reproduced every selected pentagon and its complete detector counts."
        )
    else:
        receipt.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
        bins.write_bytes(gzip.compress(counts, mtime=0))
        print(f"Measured {len(result['rings'])} held rings in two laboratories.")
    live.replay(stock, clocks, args.check)


if __name__ == "__main__":
    main()
