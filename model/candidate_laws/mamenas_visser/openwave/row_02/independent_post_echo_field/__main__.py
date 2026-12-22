"""Measure a fresh native probe outside the closed archived source echo."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..fresh_native_contour import __main__ as fresh
from ..held_oriented_lender_source import __main__ as held
from ..native_handed_field import __main__ as handed
from ..native_lender_calibration import __main__ as native
from ..source_echo_scalar import __main__ as echo

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (562313, 562327)
SHOTS = 2**24
ATTEMPTS = 8
TOL = native.TOL
ARMS = {
    "no_contact": (0, False, 0),
    "native_single": (1, False, 0),
    "native_double": (2, False, 0),
    "written_address": (1, True, 0),
    "positive_scalar": (0, False, 1),
    "negative_scalar": (0, False, -1),
}


def fresh_probe(params, stocks, local_turns, upper, n_contacts, copied, phase):
    incoming, clear, mark = fresh.cold_stock(params, stocks, upper)
    output = {}
    for sign, wave in fresh.retain(incoming, 0, 1, params[2]):
        if phase:
            wave = echo.with_phase(wave, phase)
        output[(sign,)] = list(fresh.copy_address(wave)) if copied else [wave]
    initial = output
    for _ in range(n_contacts):
        output = {
            (*key, sign): [
                handed.retained_contact(ray, 0, 2, local_turns, sign) for ray in values
            ]
            for key, values in output.items()
            for sign in (0, 1)
        }
    np.testing.assert_allclose(
        sum(np.linalg.norm(ray) ** 2 for rays in output.values() for ray in rays),
        1,
        atol=TOL,
        rtol=0,
    )
    return initial, output, clear, mark


def retained_source(wave, stock):
    reduced = np.einsum("ijkl,k->ijl", wave, stock.conj())
    return np.einsum("ijl,k->ijkl", reduced, stock)


def sign_distribution(output, clear, mark, stock, bias, joint):
    entries = []
    orbital_read = 0j
    source_weight = 0.0
    for key, values in output.items():
        found = np.zeros(3)
        for value in values:
            ray = retained_source(value, stock)
            weight = np.linalg.norm(value) ** 2
            source_weight += np.linalg.norm(ray) ** 2
            if not joint:
                ray = value
            a = np.einsum("i,j,ijkl->kl", clear.conj(), mark.conj(), ray)
            b = np.einsum("i,j,ijkl->kl", mark.conj(), clear.conj(), ray) * (
                1 - 2 * key[0]
            )
            found += [
                np.linalg.norm(a + b * np.exp(1j * bias)) ** 2 / 2,
                np.linalg.norm(a - b * np.exp(1j * bias)) ** 2 / 2,
                weight - np.linalg.norm(a) ** 2 - np.linalg.norm(b) ** 2,
            ]
            orbital_read += 2 * np.vdot(a, b)
        entries.append(found)
    result = np.array(entries)
    np.testing.assert_allclose(result.sum(), 1, atol=TOL, rtol=0)
    return result, orbital_read, source_weight


def all_modes(rng, shot, stock, probe, measured_gap, gap, upper):
    _, output, clear, mark = shot
    orientation = 1 - 2 * upper
    exposure = orientation * handed.BIAS_STEPS
    error = handed.BIAS_STEPS * sum(line["radius"] for line in probe)
    denominator = np.sin(exposure * measured_gap)
    fields = {}
    for name, restored in (("all", False), ("source_and_cold", True)):
        levels = [
            sign_distribution(output, clear, mark, stock, b, restored)
            for b in (0, -exposure * gap, exposure * gap)
        ]
        expected = levels[0][1]
        banks = [counts(rng, line[0], SHOTS) for line in levels]
        acceptance = float(banks[0][:, :2].sum() / SHOTS)
        e = radius(SHOTS)
        true_acceptance = levels[0][0][:, :2].sum()
        assert abs(acceptance - true_acceptance) <= e
        result = {
            "outcome_tape": list(output),
            "complete_sign_and_refusal_banks": [row.tolist() for row in banks],
            "calculated_source_return": float(levels[0][2]),
            "computed_block_acceptance": float(true_acceptance),
            "accepted_fraction": acceptance,
            "accepted_radius": e,
            "computed_coherence": [float(expected.real), float(expected.imag)],
        }
        if abs(denominator) > error:
            imag = (banks[1][:, 0].sum() - banks[2][:, 0].sum()) / (SHOTS * denominator)
            imag_error = (2 * e + abs(imag) * error) / (abs(denominator) - error)
            real = (banks[0][:, 0].sum() - banks[0][:, 1].sum()) / SHOTS
            spread = float(np.hypot(2 * e, imag_error))
            assert abs(complex(real, imag) - expected) <= spread
            result.update(
                {
                    "estimated_coherence": [real, imag],
                    "coherence_radius": spread,
                    "quadrature_radius": imag_error,
                    "quadrature": imag,
                }
            )
            if acceptance > e:
                conditional = complex(real, imag) / acceptance
                conditional_radius = (spread + abs(conditional) * e) / (acceptance - e)
                assert (
                    abs(conditional - expected / true_acceptance) <= conditional_radius
                )
                result.update(
                    {
                        "conditional_coherence": [conditional.real, conditional.imag],
                        "conditional_coherence_radius": conditional_radius,
                    }
                )
        fields[name] = result
    measured = fields["all"]["calculated_source_return"]
    check = counts(rng, np.array([measured, 1 - measured]), SHOTS)
    fields["source_projection_counts"] = check.tolist()
    return fields


def selected_refund(rng, initial, output, stock, params, calibration):
    _, _, turns, frame = params
    cut, end = np.zeros((6, 6)), np.zeros((6, 6))
    records = {}
    restored = 0.0
    for key, values in output.items():
        for value in values:
            source_home = retained_source(value, stock)
            for source_returned, sector_wave in enumerate(
                (value - source_home, source_home)
            ):
                for loc, wave in fresh.locations(sector_wave):
                    spectral = fresh.spectrum(frame, wave)
                    cut += spectral
                    p = spectral.sum()
                    if loc == 0:
                        for sign, changed in fresh.retain(wave, 0, 1, turns):
                            for arrival, block in fresh.locations(changed):
                                amount = float(np.linalg.norm(block) ** 2)
                                if amount <= TOL**2:
                                    continue
                                expected = spectral if arrival == 0 else spectral.T
                                np.testing.assert_allclose(
                                    fresh.spectrum(frame, block) / amount,
                                    expected / p,
                                    atol=TOL,
                                    rtol=0,
                                )
                        waiting = 2.0**-ATTEMPTS
                        end += (1 - waiting) * spectral.T + waiting * spectral
                        restored += source_returned * (1 - waiting) * spectral[3, 0]
                        for step in range(1, ATTEMPTS + 1):
                            stamp = (*key, source_returned, loc, step, 1)
                            records[stamp] = records.get(stamp, 0) + p * 2.0**-step
                        fail = (*key, source_returned, loc, ATTEMPTS, 0)
                        records[fail] = records.get(fail, 0) + p * waiting
                    else:
                        end += spectral
                        stamp = (*key, source_returned, loc, 0, int(loc == 1))
                        records[stamp] = records.get(stamp, 0) + p
                        if loc == 1:
                            restored += source_returned * spectral[0, 3]
    np.testing.assert_allclose(
        [cut.sum(), end.sum(), sum(records.values())], 1, atol=TOL, rtol=0
    )
    np.testing.assert_allclose(cut + cut.T, end + end.T, atol=TOL, rtol=0)
    bank = counts(rng, list(records.values()), SHOTS)
    combined = counts(rng, [restored, 1 - restored], SHOTS)
    start = echo.spectrum_sum(frame, initial)
    spectra = [counts(rng, data, SHOTS) for data in (start, cut, end)]
    energy = np.concatenate([x["spacing"] * np.arange(3) for x in calibration])
    ruler = energy[:, None] + energy[None, :]
    opening, first, last = [float(np.sum(ruler * values) / SHOTS) for values in spectra]
    error = 4 * max(abs(energy)) * radius(SHOTS) + 4 * sum(
        row["radius"] for row in calibration
    )
    assert abs(first - last) <= error
    still = sum(int(pop) for rec, pop in zip(records, bank, strict=True) if not rec[-1])
    return {
        "tape_plus_source_acceptance_address_attempts_home": [
            list(key) for key in records
        ],
        "all_refund_counts": bank.tolist(),
        "not_restored_to_lender": still,
        "joint_source_cold_and_charge_return_counts": combined.tolist(),
        "joint_return_probability_calculated": restored,
        "common_spectrum_entry_cut_refund": [row.tolist() for row in spectra],
        "work_at_entry_cut_and_after_refund": [opening, first, last],
        "work_change": last - first,
        "radius": error,
    }


def study(rng, params, triangle, local, stocks):
    verify = echo.forward_and_return(params, stocks, triangle, False, "coherent")
    pre_echo_source_and_tape = counts(rng, verify["joint_return"], SHOTS)
    assert pre_echo_source_and_tape[0, 0] == SHOTS
    before, restored = [
        echo.spectrum_sum(params[3], verify[x]) for x in ("before", "terminal")
    ]
    np.testing.assert_allclose(before, restored, atol=TOL, rtol=0)
    spectrum_read = [counts(rng, p, SHOTS).tolist() for p in (before, restored)]
    calibration = handed.independent_clock(rng, params[1], params[2][1])
    gap = params[1][0][1] - params[1][1][1]
    estimate = calibration[0]["spacing"] - calibration[1]["spacing"]
    brains = {}
    for arm, (n, copied, polarity) in ARMS.items():
        two = [
            fresh_probe(params, stocks, local, upper, n, copied, polarity * gap)
            for upper in (False, True)
        ]
        books = [
            all_modes(rng, shot, stocks[0], calibration, estimate, gap, upper)
            for upper, shot in enumerate(two)
        ]
        arms = {
            "probe_books": books,
            "unfiltered_coherence": held.audit_pair([entry["all"] for entry in books]),
            "joint_source_return_coherence": held.audit_pair(
                [entry["source_and_cold"] for entry in books]
            ),
        }
        if abs(gap) > TOL:
            cutoff = selected_refund(rng, *two[0][:2], stocks[0], params, calibration)
            arms["independent_work_and_refund"] = cutoff
        if not n:
            for record in books:
                assert record["source_projection_counts"] == [SHOTS, 0]
                np.testing.assert_allclose(
                    record["source_and_cold"]["computed_coherence"],
                    [np.cos(polarity * gap), np.sin(polarity * gap)],
                    atol=TOL,
                    rtol=0,
                )
        if copied:
            for record in books:
                np.testing.assert_allclose(
                    record["source_and_cold"]["computed_coherence"], 0, atol=TOL, rtol=0
                )
        if abs(gap) > TOL and (n or polarity) and not copied:
            baseline = [
                row["source_and_cold"] for row in brains["no_contact"]["probe_books"]
            ]
            current = [row["source_and_cold"] for row in books]
            comparison = held.shifts(baseline, current)
            assert comparison["terminal_scalar_rejected"] == bool(n)
            arms["comparison_with_restored_scalar_model"] = comparison
        brains[arm] = arms
    return {
        "independent_clock": calibration,
        "source_echo_joint_return": pre_echo_source_and_tape.tolist(),
        "before_and_restored_spectrum_counts": spectrum_read,
        "fresh_probe_arms": brains,
    }


def acquire(archive):
    archived = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, sources = native.enroll(archive, archived)
    assert excerpts == archived["archive_excerpts"]
    results = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        cells = []
        for (edge, _, _), (_, target) in zip(
            sources, (*native.GATES, native.DEGENERATE), strict=True
        ):
            geometry, raw = fresh.enroll(excerpts, target)
            params = fresh.appliance(edge)
            triangle = [fresh.appliance(x)[2] for x in geometry["ordered_contacts"]]
            orbital = fresh.appliance(geometry["ordered_contacts"][1])[3][:, 0]
            role = {
                name: study(rng, params, triangle, triangle[0], [source, raw[1]])
                for name, source in (
                    ("oriented", orbital),
                    ("reversed", orbital.conj()),
                    ("raw", raw[0]),
                )
            }
            for mode in ARMS:
                p = role["oriented"]["fresh_probe_arms"][mode][
                    "joint_source_return_coherence"
                ]
                m = role["reversed"]["fresh_probe_arms"][mode][
                    "joint_source_return_coherence"
                ]
                if ARMS[mode][-1] == 0:
                    np.testing.assert_allclose(
                        p["computed_orbital_even"],
                        -m["computed_orbital_even"],
                        atol=TOL,
                        rtol=0,
                    )
            cells.append(
                {"geometry": geometry, "prepared_and_raw_source_controls": role}
            )
        results.append({"seed": seed, "links": cells})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source_echo_sha256": digest(echo.RECEIPT),
        "lender_source_sha256": digest(held.RECEIPT),
        "refund_attempt_limit": ATTEMPTS,
        "started_shots_per_bank": SHOTS,
        "stations": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    result = acquire(args.archive)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Independent post-echo replay differs from the saved reads")
    for station in result["stations"]:
        for gate in station["links"][:2]:
            print(gate["geometry"]["target_and_neighbours"])
            for name, arm in gate["prepared_and_raw_source_controls"]["oriented"][
                "fresh_probe_arms"
            ].items():
                print(
                    name,
                    arm["joint_source_return_coherence"],
                    [
                        (
                            q["source_and_cold"]["calculated_source_return"],
                            q["source_and_cold"]["accepted_fraction"],
                        )
                        for q in arm["probe_books"]
                    ],
                    [
                        (arm["independent_work_and_refund"][key])
                        for key in (
                            "work_at_entry_cut_and_after_refund",
                            "not_restored_to_lender",
                        )
                    ],
                )


if __name__ == "__main__":
    main()
