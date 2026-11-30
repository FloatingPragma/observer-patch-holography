"""Compare the whole eight-sign booking menu on the retained neutral-source bench."""
import argparse
import gzip
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..weak_inertia import __main__ as bench
from ...row_02.acquisition import histogram, projector
from .census import BANK_SIZE, HERE, archive_census, menu, sensitivity

SEEDS = (390091, 390097)
STARTS = 2**20
LEVEL = 2
STRONG = math.sqrt(2)
RECEIPT = HERE / "records.json.gz"


def count_check(counts, probabilities, total):
    """Simultaneous Hoeffding screen; preserve exact structural zeros."""
    counts = np.asarray(counts)
    probs = np.asarray(probabilities)
    if counts.shape != probs.shape or counts.dtype.kind not in "iu" or counts.min() < 0 or counts.sum() != total:
        raise ValueError("Incomplete count bank")
    if not np.isfinite(probs).all() or probs.min() < -1e-12 or abs(probs.sum() - 1) > 1e-12:
        raise ValueError("Invalid predicted law")
    if np.any(counts[probs == 0]) or (total and np.max(abs(counts / total - probs)) > bench.signed_error(total, bench.FAMILY) / 2):
        raise ValueError("Counts disagree with the finite detector law")


def source_read(rng, rows):
    # Independent copies of one source are used for the comparison stock.
    strong, _, _ = bench.source_frame(STRONG)
    donor, host = strong[:, 2], strong[:, 1]
    anti = (np.eye(36) - bench.SWAP) / 2
    pair = np.kron(donor, host)
    np.testing.assert_allclose(np.vdot(pair, anti @ pair), .5, atol=1e-13, rtol=0)
    word_weights = np.array([r["words"] / 2**BANK_SIZE for r in rows])
    bookings = rng.multinomial(STARTS, word_weights)
    count_check(bookings, word_weights, STARTS)
    panels = []
    for row, starts in zip(rows, bookings, strict=True):
        k = row["negatives"]
        panel = {"negatives": k, "original_starts": int(starts)}
        panels.append(panel)
        if k == 0:
            panel["degenerate_refusals"] = int(starts)
            continue
        setting = math.sqrt(min(2, 4*k/BANK_SIZE))
        frame, _, _ = bench.source_frame(setting)
        prep_law = np.outer(abs(frame.conj().T @ donor)**2, abs(frame.conj().T @ host)**2)
        prep = histogram(rng, prep_law, starts)
        count_check(prep["draws"], prep["probability"], starts)
        admitted = prep["draws"][2][1]
        src, summary = bench.source(setting)
        # Ordinary service on the very same admitted inputs and settings.
        f, e = frame[:, 2], frame[:, 1]
        ordinary = law.channel(law.pair_kraus(law.seam_kraus((0, 1), setting)), projector(np.kron(f, e)))
        ordinary_transfer = law.probability(ordinary, projector(np.kron(e, f)))
        if abs(ordinary_transfer) > 1e-12 or abs(summary["same_source_Coulomb_marker_excess"]) > 1e-12:
            raise ArithmeticError("Ordinary transfer or charge control failed")
        emission = histogram(rng, src, admitted)
        count_check(emission["draws"], emission["probability"], admitted)
        panel.update(preparation=prep, retained_source=emission, ordinary_transfer=float(ordinary_transfer),
                     receiver_charge_excess=summary["same_source_Coulomb_marker_excess"])
    return panels


def flight(rng, setting):
    # These banks start with the admitted f/e stocks, before the emission.
    # bench.correlation counts all nonemissions, polarizer and route refusals.
    native_error = bench.structural_audit(LEVEL, setting)["max_native_operator_residual"]
    stored = {"standing": bench.phase_read(rng, setting), "hand": bench.shared_clock(rng, 1),
              "max_native_reduction_error": native_error, "windings": {}}
    for winding in (-1, 1):
        fringe = bench.qpilot(rng, LEVEL, winding)
        lags = [bench.correlation(rng, LEVEL, setting, winding, lag) for lag in (1, 2)]
        expected = [low["computed_correlation"] for low in lags]
        if any(not b["correlation_interval_99"][0] <= value <= b["correlation_interval_99"][1]
               for b, value in zip(lags, expected, strict=True)):
            raise ArithmeticError("Native rail count outside the simultaneous interval")
        try:
            v2 = bench.velocity_square(*lags)
            curvature = bench.inertia_interval(fringe["q_interval_99"], v2)
        except ArithmeticError:
            curvature = None
        stored["windings"][str(winding)] = {"spatial": fringe, "lags": lags, "curvature": curvature}
    return stored


def calibrated_ratios(panel, reference, target):
    measured = {}
    for key, item in panel["windings"].items():
        m, r = item["curvature"], reference["windings"][key]["curvature"]
        if m is None or r is None:
            measured[key] = None
            continue
        clock = panel["hand"]["elapsed_hand_angle_interval_99"]
        std = reference["hand"]["elapsed_hand_angle_interval_99"]
        ratio = [m[0]*clock[0]/(r[1]*std[1]), m[1]*clock[1]/(r[0]*std[0])]
        if not ratio[0] <= target <= ratio[1]:
            raise ArithmeticError("Independent rail and clock readings exclude the generator ratio")
        measured[key] = ratio
    return measured


def run():
    rows = menu()
    result = {"schema": 1, "menu": rows, "archive": archive_census(), "resolution": sensitivity(), "labs": {}}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        source = source_read(rng, rows)
        reference = flight(rng, STRONG)
        panels = {}
        for k in range(1, 5):
            data = flight(rng, math.sqrt(k/2))
            data["ratio_intervals"] = calibrated_ratios(data, reference, rows[k]["ratio"])
            panels[str(k)] = data
        # Identity turn preserves the sectors, alphabet, schedule and reference
        # geometry. Both terminal currents must be conserved at both lags.
        idle = [bench.correlation(rng, LEVEL, 0., 1, lag) for lag in (1, 2)]
        for bank in idle:
            if bank["computed_correlation"] != 1 or np.trace(bank["launch_terminal_rail_counts"]) != bank["accepted"]:
                raise ArithmeticError("Identity-turn control changed a launch direction")
        result["labs"][str(seed)] = {"source": source, "fixed_reference": reference, "flights_by_capped_k": panels,
                                     "zero_turn": idle, "rod": bench.pulse(rng, LEVEL, 0.)}
    return result


def canonical(result):
    # Integer counts remain exact. Precision is well below the measured bands.
    if isinstance(result, dict):
        return {k: canonical(v) for k, v in result.items()}
    if isinstance(result, (tuple, list)):
        return [canonical(v) for v in result]
    if isinstance(result, (float, np.floating)):
        return round(float(result), 11) or 0.
    if isinstance(result, np.integer):
        return int(result)
    return result


def main():
    from .verify import authenticate, compare_portable, read_receipt, verify

    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true", help="require exact seeded reproduction")
    modes.add_argument("--check-portable", action="store_true", help="verify seeded readouts across numerical builds")
    args = parser.parse_args()
    record = canonical(run())
    if args.write:
        verify(record)
        payload = json.dumps(record, separators=(",", ":"), allow_nan=False).encode()
        authenticate(payload)
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    if args.check or args.check_portable:
        saved = read_receipt(RECEIPT)
        verify(saved)
        verify(record)
        if args.check_portable:
            compare_portable(saved, record)
        elif saved != record:
            raise ValueError("Seeded replay differs from the published station counts or readings")
    print(json.dumps({"resolution": record["resolution"], "archive_by_k": record["archive"]["total_by_k"],
                      "measured": {s: {k: p["ratio_intervals"] for k, p in lab["flights_by_capped_k"].items()}
                                   for s, lab in record["labs"].items()}}, indent=2))


if __name__ == "__main__":
    main()
