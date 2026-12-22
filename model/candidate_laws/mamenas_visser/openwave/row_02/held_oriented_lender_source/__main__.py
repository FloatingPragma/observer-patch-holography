"""Distinguish a held oriented stock from a scalar only at the gateway cut."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..fresh_native_contour import __main__ as fresh
from ..native_handed_field import __main__ as handed
from ..native_lender_calibration import __main__ as native

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (555013, 555031)
SHOTS = fresh.SHOTS
TOL = native.TOL


def mixture(layers):
    left, right = layers
    np.testing.assert_equal(list(left), list(right))
    return {
        key: [ray / np.sqrt(2) for panel in (left, right) for ray in panel[key]]
        for key in left
    }


def detector(rng, stage, calibration, gap, upper, scalar=0):
    signs, clear, mark = stage
    signed = fresh.phase_quote(rng, stage, calibration, gap, upper, scalar)
    unbiased, exact, p = fresh.decode_layer(signs, clear, mark, 0, scalar)
    cold = counts(rng, unbiased, SHOTS)
    p_hat = float(cold[:, :2].sum() / SHOTS)
    real = float((cold[:, 0].sum() - cold[:, 1].sum()) / SHOTS)
    e = radius(SHOTS)
    assert abs(p_hat - p) <= e and abs(real - exact.real) <= 2 * e
    result = {
        **signed,
        "zero_bias_sign_and_complement_counts": cold.tolist(),
        "accepted_fraction": p_hat,
        "accepted_radius": e,
        "computed_sign_prefix_distribution": unbiased.sum(axis=1).tolist(),
    }
    if "quadrature" in signed:
        value = real + 1j * signed["quadrature"]
        error = float(np.hypot(2 * e, signed["quadrature_radius"]))
        assert abs(value - exact) <= error
        result.update(
            {"estimated_coherence": [value.real, value.imag], "coherence_radius": error}
        )
    return result


def audit_pair(readouts):
    first, second = readouts
    a, b = (complex(*row["computed_coherence"]) for row in readouts)
    result = {
        "computed_orbital_even": (a + b).imag / 2,
        "computed_orbital_odd": (a - b).imag / 2,
    }
    if "estimated_coherence" in first and "estimated_coherence" in second:
        x, y = (complex(*row["estimated_coherence"]) for row in readouts)
        error = sum(row["quadrature_radius"] for row in readouts) / 2
        for name, phase in (("even", (x + y).imag / 2), ("odd", (x - y).imag / 2)):
            assert abs(phase - result[f"computed_orbital_{name}"]) <= error
            result[name] = phase
        result["radius"] = error
    return result


def shifts(reference, test):
    rows = []
    for lower, raised in zip(reference, test, strict=True):
        z = complex(*lower["estimated_coherence"])
        w = complex(*raised["estimated_coherence"])
        ez, ew = lower["coherence_radius"], raised["coherence_radius"]
        accepted_difference = raised["accepted_fraction"] - lower["accepted_fraction"]
        accepted_error = raised["accepted_radius"] + lower["accepted_radius"]
        visibility_difference = abs(w) - abs(z)
        difference_bound = ez + ew
        assert min(abs(z) - ez, abs(w) - ew) > 0
        delta = float(np.angle(w * z.conjugate()))
        delta_error = float(np.arcsin(ez / abs(z)) + np.arcsin(ew / abs(w)))
        rows.append(
            {
                "phase_shift": delta,
                "phase_radius": delta_error,
                "accepted_fraction_change": accepted_difference,
                "acceptance_radius": accepted_error,
                "visibility_change": visibility_difference,
                "visibility_radius": difference_bound,
            }
        )
    angle_diff = rows[0]["phase_shift"] - rows[1]["phase_shift"]
    angle_radius = sum(row["phase_radius"] for row in rows)
    return {
        "probe_comparisons": rows,
        "phase_shift_disagreement": angle_diff,
        "phase_disagreement_radius": angle_radius,
        "terminal_scalar_rejected": abs(angle_diff) > angle_radius
        or any(
            abs(row["accepted_fraction_change"]) > row["acceptance_radius"]
            or abs(row["visibility_change"]) > row["visibility_radius"]
            for row in rows
        ),
    }


def records(rng, params, spectra, clocks, triangle, cold, registered):
    _, rails, turns, _ = params
    gap = rails[0][1] - rails[1][1]
    probe_calibration = handed.independent_clock(rng, rails, turns[1])
    source = {}
    for label, orbital in spectra.items():
        matched = [orbital, cold[1]]
        source[label] = [
            (*fresh.tracks(params, matched, triangle, upper),)
            for upper in (False, True)
        ]
    source["deoriented"] = [
        ([mixture([a, b]) for a, b in zip(left, right, strict=True)], clear, mark)
        for (left, clear, mark), (right, _, _) in zip(
            source["present"], source["reversed"], strict=True
        )
    ]
    panels = {
        name: [(track[-1], clear, mark) for track, clear, mark in trials]
        for name, trials in source.items()
    }
    for upper in (0, 1):
        for a, b in (
            ("present", "reversed"),
            ("removed", "removed"),
            ("deoriented", "deoriented"),
        ):
            x, y = panels[a][upper], panels[b][1 - upper]
            dx, zx, px = fresh.decode_layer(*x, 0)
            dy, zy, py = fresh.decode_layer(*y, 0)
            np.testing.assert_allclose([zx, px], [zy.conjugate(), py], atol=TOL, rtol=0)
            np.testing.assert_allclose(dx, dy, atol=TOL, rtol=0)
    prepared_phase = np.exp(1j * np.pi / 3) * spectra["present"]
    for upper in (0, 1):
        track, clear, mark = fresh.tracks(
            params, [prepared_phase, cold[1]], triangle, upper
        )
        reference = fresh.decode_layer(*panels["present"][upper], 0)
        tested = fresh.decode_layer(track[-1], clear, mark, 0)
        for value, check in zip(reference, tested, strict=True):
            np.testing.assert_allclose(value, check, atol=TOL, rtol=0)
    readouts = {
        name: [
            detector(rng, stage, probe_calibration, gap, upper)
            for upper, stage in enumerate(stages)
        ]
        for name, stages in panels.items()
    }
    for upper in (0, 1):
        track, clear, mark = fresh.tracks(
            params, [spectra["present"], cold[1]], triangle, upper, copied=True
        )
        if upper == 0:
            readouts["copied"] = []
        readouts["copied"].append(
            detector(rng, (track[-1], clear, mark), probe_calibration, gap, upper)
        )
        assert abs(complex(*readouts["copied"][-1]["computed_coherence"])) <= TOL
    results = {
        "source_reference_clock": clocks,
        "probe_reference_clock": probe_calibration,
        "matched_orientations": readouts,
        "paired_phase_comparisons": {
            key: audit_pair(value) for key, value in readouts.items()
        },
    }
    if abs(gap) > TOL:
        scalar = {}
        for sign in (1, -1):
            scalar[str(sign)] = [
                detector(rng, stage, probe_calibration, gap, upper, scalar=sign * gap)
                for upper, stage in enumerate(panels["removed"])
            ]
        measured = {
            name: shifts(readouts["removed"], measured)
            for name, measured in readouts.items()
            if name in ("present", "reversed", "deoriented")
        }
        calibrated = {
            name: shifts(readouts["removed"], measured)
            for name, measured in scalar.items()
        }
        for name, row in calibrated.items():
            for entry in row["probe_comparisons"]:
                assert (
                    abs(entry["phase_shift"] - int(name) * gap) <= entry["phase_radius"]
                )
            assert not row["terminal_scalar_rejected"]
        occupation = {
            arm: {
                str(use): fresh.work_read(
                    rng,
                    fresh.work_law(params, [orbital, cold[1]], triangle, use),
                    probe_calibration,
                )
                for use in (False, True)
            }
            for arm, orbital in spectra.items()
        }
        results.update(
            {
                "terminal_scalar_comparisons": measured,
                "planted_scalar_outcomes": scalar,
                "planted_scalar_compared_with_raw": calibrated,
                "separate_work_loan_and_refund": occupation,
                "archive_cold_heralds": registered,
                "borrowed_gap_for_scalar_sensitivity": gap,
            }
        )
    return results


def independent_lots(seed, apertures, records_in, blocks):
    rng = np.random.default_rng(seed + 1)
    laws = {}
    for mode in ("present", "reversed", "removed"):
        per_gate = []
        for (addresses, stocks), (edge, _, _), block in zip(
            apertures[:2], records_in[:2], blocks[:2], strict=True
        ):
            prepared = fresh.appliance(addresses["ordered_contacts"][1])[3][:, 0]
            chosen = {
                "present": prepared,
                "reversed": prepared.conj(),
                "removed": stocks[0],
            }[mode]
            path = [
                fresh.appliance(contact)[2] for contact in addresses["ordered_contacts"]
            ]
            charts = {
                str(use): fresh.work_law(
                    fresh.appliance(edge), [chosen, stocks[1]], path, use
                )
                for use in (False, True)
            }
            per_gate.append((charts, block["outcomes"]["probe_reference_clock"]))
        lots = {
            lot: [
                fresh.work_read(rng, chart[str(bit == "1")], clock)
                for bit, (chart, clock) in zip(lot, per_gate, strict=True)
            ]
            for lot in ("00", "10", "01", "11")
        }
        contrast = {}
        for key in ("per_start_observed_loan_work", "per_start_observed_refund_work"):
            observed = sum(
                sign * row[key]
                for lot, sign in (("00", 1), ("10", -1), ("01", -1), ("11", 1))
                for row in lots[lot]
            )
            error = sum(row["radius"] for rows in lots.values() for row in rows)
            assert abs(observed) <= error
            contrast[key] = {"observed": observed, "radius": error}
        laws[mode] = {"blank_single_and_pair": lots, "connected_work": contrast}
    return laws


def acquire(archive):
    previous = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    source_record = json.loads(gzip.decompress(fresh.RECEIPT.read_bytes()))
    excerpts, _, records_in = native.enroll(archive, previous)
    assert excerpts == previous["archive_excerpts"]
    apertures = [
        fresh.enroll(excerpts, target)
        for _, target in (*native.GATES, native.DEGENERATE)
    ]
    output = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        blocks = []
        for k, ((edge, _, _), (addresses, stocks)) in enumerate(
            zip(records_in, apertures, strict=True)
        ):
            assert (
                json.loads(json.dumps(addresses))
                == source_record["stations"][0]["gateways"][k]["ordered_contour"]
            )
            contour = [
                fresh.appliance(contact)[2] for contact in addresses["ordered_contacts"]
            ]
            _, local_rails, local_turns, clock_frame = fresh.appliance(
                addresses["ordered_contacts"][1]
            )
            native_clock = handed.independent_clock(rng, local_rails, local_turns[1])
            reference = clock_frame[:, 0]
            cold_p = abs(np.vdot(reference, stocks[0])) ** 2
            upper_p = abs(np.vdot(reference.conj(), stocks[0])) ** 2
            assert abs(cold_p - upper_p) <= TOL
            sampled = [
                counts(rng, [1 - p, p], SHOTS).tolist() for p in (cold_p, upper_p)
            ]
            chosen = {
                "present": reference,
                "reversed": reference.conj(),
                "removed": stocks[0],
            }
            blocks.append(
                {
                    "ordered_contour": addresses,
                    "reference_address": addresses["target_and_neighbours"][1],
                    "source_herald_hits": sampled,
                    "outcomes": records(
                        rng,
                        fresh.appliance(edge),
                        chosen,
                        native_clock,
                        contour,
                        stocks,
                        sampled,
                    ),
                }
            )
        output.append(
            {
                "seed": seed,
                "links": blocks,
                "independent_four_work_lots": independent_lots(
                    seed, apertures, records_in, blocks
                ),
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "archived_lender_sha256": digest(native.RECEIPT),
        "fresh_contour_sha256": digest(fresh.RECEIPT),
        "trials_per_bank": SHOTS,
        "stations": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the original archived sphere")
    result = acquire(args.archive)
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Held source replay differs from the stored receipt")
    for station in result["stations"]:
        for link in station["links"][:2]:
            info = link["outcomes"]
            print(link["reference_address"], info["paired_phase_comparisons"])
            print(
                "Held source as terminal scalar",
                info["terminal_scalar_comparisons"]["present"],
            )
            print(
                "Work",
                [
                    (k, a["True"]["per_start_mean_excitation"])
                    for k, a in info["separate_work_loan_and_refund"].items()
                ],
            )


if __name__ == "__main__":
    main()
