"""Coincident readings of two calibrated endpoint charges, with resolved bookings."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import (
    __main__ as gauge,
)
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
INPUTS = ("00", "01", "10", "11")
ARMS = ("frozen", "live", "live_original_frame", "exchange", "parked",
        "sector_frozen", "sector_live", "sector_exchange")
TIMES = (0, 1, 4, 7, 8, 16, 32)
SEEDS = (437081, 437089)
N, BUDGET = 2**28, 32768
ALPHA = 0.01
EPS = math.sqrt(2 * math.log(2 * BUDGET / ALPHA) / N)
ZERO = -math.expm1(math.log(ALPHA / (2 * BUDGET)) / N)


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_inputs():
    row = next(x for x in json.loads(gauge.SEAM.read_bytes())["results"]
               if x["source_squared_mismatch"] == 0.64)
    phi = row["stock_booking"]["phi_estimate"]
    chart = HERE.parent / "results.json"
    poles = [x["endpoint_everywhere"]["pole"]["W+"] for x in json.loads(chart.read_bytes())["labs"]]
    tapes = json.loads((rest.HERE / "results.json").read_bytes())["clock_bits"]
    return phi, poles, tapes, {
        "source_booking": file_hash(gauge.SEAM), "chart_poles": file_hash(chart),
        "clock_tapes": file_hash(rest.HERE / "results.json"),
        "protocol": file_hash(HERE / "PROTOCOL.frozen.txt"),
    }


def frame(unitary):
    """Construct two local charge standards from the physical real rotation."""
    rotation = unitary[:3, :3].real
    axis = np.array([rotation[2, 1] - rotation[1, 2], rotation[0, 2] - rotation[2, 0],
                     rotation[1, 0] - rotation[0, 1]])
    axis /= np.linalg.norm(axis)
    x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    x /= np.linalg.norm(x)
    circular = (x - 1j * np.cross(axis, x)) / math.sqrt(2)
    return np.column_stack(((axis + circular) / math.sqrt(2),
                            (axis - circular) / math.sqrt(2), circular.conj()))


def polarimeter(basis, phase):
    if not phase:
        return basis
    a, b, outside = basis.T
    return np.column_stack(((a - 1j * b) / math.sqrt(2),
                            (a + 1j * b) / math.sqrt(2), outside))


def local_readings(source, detector, delivered):
    return abs(detector.conj().T @ delivered @ source)**2


def fired_weights(t, a, b, live):
    if not live:
        return [(t, 1.)]
    # AA and BB have unit SWAP expectation. Identical product unitaries on
    # independently repeated pure inputs preserve their original overlap.
    p = float((1 - abs(np.vdot(a, b))**2) / 2)
    p = float(np.clip(round(p, 13), 0, 0.5))
    return [(k, math.comb(t, k) * p**k * (1 - p)**(t - k))
            for k in range(t + 1) if p > 0 or k == 0]


def exchange_probabilities(a, b, t, angle):
    probs = np.zeros((3, 3))
    if a == b:
        probs[a, b] = 1
    else:
        p = np.sin(t * angle / 2)**2
        probs[a, b], probs[b, a] = 1 - p, p
    return probs


def prepare_settings(phi):
    frozen = sum(law.seam_kraus((0, 1), math.sqrt(phi)))
    full = sum(law.seam_kraus((0, 1), math.sqrt(2)))
    angle = math.acos(float((frozen[:3, :3].trace().real - 1) / 2))
    return frozen, full, frame(frozen), frame(full), angle


def alternatives(arm, t, label, phase, settings):
    frozen, full, frozen_frame, full_frame, angle = settings
    a, b = map(int, label)
    if arm.endswith("exchange"):
        return [(t, exchange_probabilities(a, b, t, angle))]
    live = arm.startswith("live") or arm == "sector_live"
    sector = arm.startswith("sector")
    if arm == "parked":
        return [(0, np.outer(np.eye(3)[:, a], np.eye(3)[:, b]))]
    u = full if live else frozen
    basis = full_frame if arm == "live" else frozen_frame
    logical = np.eye(6, dtype=complex)[:, [0, 3]] if sector else basis
    a_in, b_in = logical[:, a], logical[:, b]
    branches = []
    for k, weight in fired_weights(t, a_in, b_in, live):
        uk = np.linalg.matrix_power(u if sector else u[:3, :3], k)
        if sector:
            def sectors(v):
                w = uk @ v
                return np.array([np.vdot(w, p @ w).real for p in law.SECTORS] + [0.])
            da, db = sectors(a_in), sectors(b_in)
        else:
            da = local_readings(a_in, basis, uk)
            db = local_readings(b_in, polarimeter(basis, phase), uk)
        branches.append((k, weight * np.outer(da, db)))
    return branches


def bank(rng, branches):
    p = np.stack([probs for _, probs in branches]).round(13).ravel()
    if min(p) < 0 or abs(sum(p) - 1) > 3e-11:
        raise ArithmeticError("Incomplete two-charge and booking counter")
    draw = rng.multinomial(N, p / sum(p)).reshape(-1, 3, 3)
    by_booking = [[k, counts.ravel().tolist()]
                  for (k, _), counts in zip(branches, draw, strict=True)]
    return by_booking, draw.sum(axis=0)


def probability(n):
    x = n / N
    if n == 0:
        return [x, 0., ZERO]
    if n == N:
        return [x, 1 - ZERO, 1.]
    return [x, max(0., x - EPS / 2), min(1., x + EPS / 2)]


def totals(draw, source):
    a, b = map(int, source)
    changed = sum(draw[i, j] for i in (0, 1) for j in (0, 1) if i + j != a + b)
    return {"opposite_transfer": probability(draw[b, a]) if a != b else None,
            "total_charge_changed": probability(changed),
            "both_labels_flipped": probability(draw[1 - a, 1 - b]),
            "outside": probability(draw[2].sum() + draw[:2, 2].sum())}


def clock_angle(z):
    return np.angle(z), math.asin(math.sqrt(2) * EPS / abs(z))


def frequency(short, long, t):
    a, da = clock_angle(short)
    b, db = clock_angle(long)
    possible = [(b + 2 * math.pi * k) / t for k in range(t + 1)
                if 0 <= (b + 2 * math.pi * k) / t <= math.pi
                and abs((b + 2 * math.pi * k) / t - a) <= da + db / t]
    if len(possible) != 1:
        raise ValueError("The short clock fails to identify a winding")
    return [possible[0], possible[0] - db / t, possible[0] + db / t]


def acquire(rng, settings):
    raw, summary = {}, {}
    for arm in ARMS:
        fringe = {}
        populations = {}
        raw[arm] = {}
        phase_arm = arm in ("frozen", "live", "live_original_frame")
        for t in TIMES:
            populations[t], raw[arm][t] = {}, {}
            for label in INPUTS:
                hist, qq = bank(rng, alternatives(arm, t, label, False, settings))
                raw[arm][t][label] = {"both_charges": hist}
                populations[t][label] = totals(qq, label)
                if label == "10" and phase_arm:
                    hist_y, qy = bank(rng, alternatives(arm, t, label, True, settings))
                    raw[arm][t][label]["first_charge_second_phase"] = hist_y
                    x, y = [(v[:, 0].sum() - v[:, 1].sum()) / N for v in (qq, qy)]
                    fringe[t] = complex(x, y)
        result = {"seventh_stop": populations[7],
                  "max_total_change": max(v["total_charge_changed"][0]
                                          for row in populations.values() for v in row.values()),
                  "max_outside": max(v["outside"][0] for row in populations.values() for v in row.values())}
        if phase_arm:
            result["fringe"] = {t: [v.real, v.imag] for t, v in fringe.items()}
        if arm in ("frozen", "live"):
            t = 32 if arm == "frozen" else 8
            result["frequency_from_short_long"] = frequency(fringe[1], fringe[t], t)
        if arm == "live":
            delta = math.sqrt(2) * EPS
            pred_error = 7 * max(1., abs(fringe[1]))**6 * delta
            result["held_fringe"] = {
                "measured_visibility": abs(fringe[7]),
                "one_step_forecast_visibility": abs(fringe[1]**7),
                "complex_residual": abs(fringe[7] - fringe[1]**7),
                "joint_complex_radius": delta + pred_error,
            }
        summary[arm] = result
    return raw, summary


def lowest_exchange(k, allowed):
    """Minimum of sin⁴(kω/2) over the closed independently measured angle range."""
    _, lo, hi = allowed
    lower, upper = k * lo / 2, k * hi / 2
    if math.ceil(lower / math.pi) <= math.floor(upper / math.pi):
        return 0.
    return min(math.sin(lower)**4, math.sin(upper)**4)


def stop_histories(k, orthogonal, deadline=96):
    if not orthogonal:
        return [(deadline, 0, 1.)]
    # Negative-binomial first arrival, followed by every distinct timeout.
    stops = [(t, k, math.comb(t - 1, k - 1) * 2.**-t)
             for t in range(k, deadline + 1)]
    return stops + [(deadline, fired, math.comb(deadline, fired) * 2.**-deadline)
                    for fired in range(k)]


def stopped_clock(rng, settings):
    _, full, _, basis, _ = settings
    unitary = full[:3, :3]
    calibration, fringe = {}, {}
    for t in (1, 8, 32):
        ut = np.linalg.matrix_power(unitary, t)
        a = local_readings(basis[:, 1], basis, ut)
        readings, calibration[t] = [], {}
        for phase, key in ((False, "charge"), (True, "phase")):
            b = local_readings(basis[:, 0], polarimeter(basis, phase), ut)
            hist, qq = bank(rng, [(t, np.outer(a, b))])
            calibration[t][key] = hist
            readings.append((qq[:, 0].sum() - qq[:, 1].sum()) / N)
        fringe[t] = complex(*readings)
    allowed = frequency(fringe[1], fringe[32], 32)
    k = next((j for j in range(1, 65) if lowest_exchange(j, allowed) > 0.999), None)
    data = {"active_turn_frequency": allowed, "stop_after_fires": k, "deadline": 96}
    raw = {"calibration": calibration}
    if k is None:
        return raw, data
    timeout = sum(p for _, j, p in stop_histories(k, True) if j < k)
    data["orthogonal_input_timeout_probability"] = timeout
    data["all_start_exchange_lower_from_calibration"] = lowest_exchange(k, allowed) * (1 - timeout)
    powers = [np.linalg.matrix_power(unitary, j) for j in range(k + 1)]
    for which in ("source_dependent", "independent_comparison_stocks"):
        data[which], raw[which] = {}, {}
        for label in INPUTS:
            a, b = map(int, label)
            branches = stop_histories(k, a != b or which == "independent_comparison_stocks")
            probabilities = []
            for t, j, p in branches:
                aa = local_readings(basis[:, a], basis, powers[j])
                bb = local_readings(basis[:, b], basis, powers[j])
                probabilities.append(((t, j), p * np.outer(aa, bb)))
            hist, qq = bank(rng, probabilities)
            raw[which][label] = hist
            timeout = sum(sum(counts) for (_, j), counts in hist if j < k)
            entry = totals(qq, label)
            entry.update(correct_exchange=probability(qq[b, a]), timeout=probability(timeout))
            data[which][label] = entry
    return raw, data


def canonical(obj):
    def native(x):
        if isinstance(x, (float, np.floating)):
            return round(float(x), 12)
        if isinstance(x, dict):
            return {k: native(v) for k, v in x.items()}
        if isinstance(x, list):
            return list(map(native, x))
        return x
    return (json.dumps(native(obj), indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()


def run():
    phi, poles, tapes, assets = read_inputs()
    raw = {"schema": "oph.mv.charged_resonance.banks.v1", "starts_per_bank": N, "labs": []}
    results = {"schema": "oph.mv.charged_resonance.v1", "squared_contrast": phi,
               "assets": assets, "seeds": SEEDS, "starts_per_bank": N,
               "simultaneous_coverage": 1 - ALPHA, "signed_radius": EPS,
               "zero_upper": ZERO, "labs": []}
    settings = prepare_settings(phi)
    assets["stopping_protocol"] = file_hash(HERE / "STOPPING_PROTOCOL.md")
    raw["stopping_banks"] = []
    for seed, chart, tape in zip(SEEDS, poles, tapes, strict=True):
        rng = np.random.default_rng(seed)
        banks, measured = acquire(rng, settings)
        stopping_banks, measured["stop_clock"] = stopped_clock(rng, settings)
        raw["stopping_banks"].append(stopping_banks)
        raw["labs"].append(banks)
        measured["independent_chart_W_interval"] = chart
        ticks = np.flatnonzero(tape) + 1
        if len(ticks) < 96:
            raise ValueError("Fewer than 96 recorded accepted ticks")
        measured["stop_clock"]["deadline_opportunity"] = int(ticks[95])
        measured["clock_opportunities"] = {t: int(ticks[t - 1]) if t else 0 for t in TIMES}
        results["labs"].append(measured)
    raw_bytes = (json.dumps(raw, separators=(",", ":"), ensure_ascii=False) + "\n").encode()
    results["uncompressed_counts_sha256"] = hashlib.sha256(raw_bytes).hexdigest()
    return canonical(results), raw_bytes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result, raw = run()
    rp, hp = HERE / "results.json", HERE / "counts.json.gz"
    if args.check:
        if rp.read_bytes() != result or gzip.decompress(hp.read_bytes()) != raw:
            raise SystemExit("The two-endpoint charged-resonance receipts differ")
        print("Both stations reproduced the native clocks, charge histories and matched exchange controls.")
    else:
        rp.write_bytes(result)
        hp.write_bytes(gzip.compress(raw, mtime=0))


if __name__ == "__main__":
    main()
