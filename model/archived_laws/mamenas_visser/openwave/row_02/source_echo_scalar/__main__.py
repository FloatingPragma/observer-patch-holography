"""Test source closure and scalar sensitivity under coherent and copied-tape echoes."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..fresh_native_contour import __main__ as fresh
from ..held_oriented_lender_source import __main__ as held
from ..native_handed_field import __main__ as handed
from ..native_lender_calibration import __main__ as native

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (558917, 558931)
SHOTS = 2**24
ZERO = (0,) * len(fresh.CONTACTS)
TOL = native.TOL


def project(wave, a, b, bit):
    return (wave + (1 - 2 * bit) * np.swapaxes(wave, a, b)) / 2


def inverse_turn(wave, a, b, u):
    return handed.on_port(handed.on_port(wave, u.conj().T, a), u.conj().T, b)


def contour(wave, turns):
    branches = {(): wave}
    for (a, b), book in zip(fresh.CONTACTS, turns, strict=True):
        branches = {
            (*key, bit): selected
            for key, value in branches.items()
            for bit, selected in fresh.retain(value, a, b, book)
        }
    return branches


def invert(branches, turns):
    waves = dict(branches)
    for index in reversed(range(len(turns))):
        a, b = fresh.CONTACTS[index]
        rotation = turns[index]
        next_waves = {}
        for key, v in waves.items():
            if key[index]:
                continue
            complement = (*key[:index], 1, *key[index + 1 :])
            plus = inverse_turn(v, a, b, rotation[0])
            minus = inverse_turn(waves[complement], a, b, rotation[1])
            next_waves[key] = project(plus, a, b, 0) + project(minus, a, b, 1)
            next_waves[complement] = project(plus, a, b, 1) + project(minus, a, b, 0)
        waves = next_waves
    return waves


def with_phase(wave, argument):
    w = wave.copy()
    w[3:] *= np.exp(1j * argument)
    return w


def forward_and_return(params, sources, turns, upper, mode, phase=0):
    prepared, clear, mark = fresh.cold_stock(params, sources, upper)
    original, intermediate, terminal = {}, {}, {}
    tape_population, source_population = np.zeros(2), np.zeros(2)
    book_tapes = {
        bits: k for k, bits in enumerate(product(range(2), repeat=len(turns)))
    }
    copied_return = np.zeros((2, len(book_tapes), len(book_tapes)))
    joint_return = np.zeros((2, 2))
    final_waves = []
    for first, incoming in fresh.retain(prepared, 0, 1, params[2]):
        original[(first,)] = [incoming]
        sent = with_phase(incoming, phase) if mode == "outside" else incoming
        branches = contour(sent, turns)
        intermediate[(first,)] = list(branches.values())
        if mode == "inside":
            branches = {k: with_phase(w, phase) for k, w in branches.items()}
        if mode in ("coherent", "outside", "inside"):
            cohorts = [(None, invert(branches, turns))]
        elif mode == "copied":
            cohorts = [
                (
                    key,
                    invert(
                        {
                            k: w if k == key else np.zeros_like(w)
                            for k, w in branches.items()
                        },
                        turns,
                    ),
                )
                for key in branches
            ]
        else:
            cohorts = [(None, branches)]
        waves = []
        for copy, section in cohorts:
            for key, ray in section.items():
                weight = np.linalg.norm(ray) ** 2
                spectator = np.einsum(
                    "ijkl,k,l->ij", ray, sources[0].conj(), sources[1].conj()
                )
                returned = np.linalg.norm(spectator) ** 2
                scratch_failed = int(key != ZERO)
                joint_return[scratch_failed] += [returned, weight - returned]
                tape_population[scratch_failed] += weight
                source_population[0] += returned
                source_population[1] += weight - returned
                waves.append(ray)
                if copy is not None:
                    copied_return[first, book_tapes[copy], book_tapes[key]] += weight
                final_waves.append(
                    (first, copy if copy is not None else (-1,) * len(key), key, ray)
                )
        terminal[(first,)] = waves
        if mode in ("coherent", "outside"):
            np.testing.assert_allclose(cohorts[0][1][ZERO], sent, atol=TOL, rtol=0)
            for key, w in cohorts[0][1].items():
                if key != ZERO:
                    np.testing.assert_allclose(w, 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(
        [tape_population.sum(), source_population.sum()], 1, atol=TOL, rtol=0
    )
    return {
        "phase": (terminal, clear, mark),
        "joint_return": joint_return,
        "copied_and_returned_tape": copied_return,
        "tape": tape_population,
        "source": source_population,
        "before": original,
        "held": intermediate,
        "terminal": terminal,
        "final_waves": final_waves,
    }


def refund(frame, turn, branches):
    stage = np.zeros((6, 6))
    statuses = {}
    for first, copy, tape, wave in branches:
        for location, here in fresh.locations(wave):
            if location == 0:
                offers = list(fresh.retain(here, 0, 1, turn))
            else:
                offers = [(-1, here)]
            for sign, output in offers:
                for end, ray in fresh.locations(output):
                    weight = float(np.linalg.norm(ray) ** 2)
                    stage += fresh.spectrum(frame, ray)
                    label = (first, *copy, *tape, location, sign, end)
                    statuses[label] = statuses.get(label, 0.0) + weight
    np.testing.assert_allclose(
        [sum(statuses.values()), stage.sum()], 1, atol=TOL, rtol=0
    )
    return statuses, stage


def spectrum_sum(frame, matrix):
    total = sum(
        (fresh.spectrum(frame, ray) for values in matrix.values() for ray in values),
        np.zeros((6, 6)),
    )
    np.testing.assert_allclose(total.sum(), 1, atol=TOL, rtol=0)
    return total


def work_quote(rng, curve, params, calibration):
    frame = params[3]
    spectral = [
        spectrum_sum(frame, curve[label]) for label in ("before", "held", "terminal")
    ]
    rubrics, after = refund(frame, params[2], curve["final_waves"])
    population = counts(rng, list(rubrics.values()), SHOTS)
    before_refund = spectral[-1]
    # The common generator labels are the same at both endpoints. The
    # actual refund may exchange two labels and preserves their summed law.
    np.testing.assert_allclose(
        before_refund + before_refund.T, after + after.T, atol=TOL, rtol=0
    )
    raw = [counts(rng, outcomes, SHOTS) for outcomes in (*spectral, after)]
    sectors = np.concatenate([row["spacing"] * np.arange(3) for row in calibration])
    values = sectors[:, None] + sectors[None, :]
    sampled = [float(np.sum(value * values) / SHOTS) for value in raw]
    model = [float(np.sum(value * values)) for value in (*spectral, after)]
    error = 2 * max(abs(sectors)) * radius(SHOTS) + 2 * sum(
        row["radius"] for row in calibration
    )
    assert max(abs(np.asarray(sampled) - model)) <= error
    assert abs(sampled[-1] - sampled[-2]) <= 2 * error
    return {
        "observed_spectral_sums": sampled,
        "computed_spectral_sums": model,
        "spectral_banks": [r.tolist() for r in raw],
        "radius": error,
        "native_refund_tape": [list(k) for k in rubrics],
        "native_refund_counts": population.tolist(),
    }


def compare(rng, params, source, turns, calibration):
    gap = params[1][0][1] - params[1][1][1]
    base = []
    for upper in (False, True):
        prepared, clear, mark = fresh.cold_stock(params, source, upper)
        split = {(s,): [wave] for s, wave in fresh.retain(prepared, 0, 1, params[2])}
        base.append(held.detector(rng, (split, clear, mark), calibration, gap, upper))
    result = {"initial_split_banks": base, "echo_arms": {}}
    for label, mode, phase in (
        ("forward_only", "forward", 0),
        ("coherent_echo", "coherent", 0),
        ("copied_tape_echo", "copied", 0),
        ("external_positive", "outside", gap),
        ("external_negative", "outside", -gap),
        ("mid_echo_positive", "inside", gap),
        ("mid_echo_negative", "inside", -gap),
    ):
        pair = []
        reset = []
        energy = None
        for upper in (False, True):
            run = forward_and_return(params, source, turns, upper, mode, phase)
            meter = held.detector(rng, run["phase"], calibration, gap, upper)
            pair.append(meter)
            reset.append(
                {
                    "computed_tape_and_source_return": [
                        float(run["tape"][0]),
                        float(run["source"][0]),
                    ],
                    "independent_tape_counts": counts(rng, run["tape"], SHOTS).tolist(),
                    "joint_tape_and_source_counts": counts(
                        rng, run["joint_return"], SHOTS
                    ).tolist(),
                    "independent_source_counts": counts(
                        rng, run["source"], SHOTS
                    ).tolist(),
                }
            )
            if mode == "copied":
                reset[-1]["original_copy_and_returned_tape_counts"] = counts(
                    rng, run["copied_and_returned_tape"], SHOTS
                ).tolist()
            if not upper:
                energy = work_quote(rng, run, params, calibration)
        if mode in ("coherent", "outside"):
            assert all(
                x["independent_tape_counts"] == [SHOTS, 0]
                and x["independent_source_counts"] == [SHOTS, 0]
                for x in reset
            )
            for meter, reference in zip(pair, base, strict=True):
                z = complex(*reference["computed_coherence"])
                actual = complex(*meter["computed_coherence"])
                np.testing.assert_allclose(
                    actual, z * np.exp(1j * phase), atol=TOL, rtol=0
                )
                np.testing.assert_allclose(
                    meter["computed_block_acceptance"],
                    reference["computed_block_acceptance"],
                    atol=TOL,
                    rtol=0,
                )
            assert (
                abs(
                    energy["observed_spectral_sums"][-2]
                    - energy["observed_spectral_sums"][0]
                )
                <= 2 * energy["radius"]
            )
        entry = {
            "readouts": pair,
            "source_and_tape_return": reset,
            "cold_work_and_refund": energy,
        }
        if abs(gap) > TOL and all(
            "estimated_coherence" in row
            and abs(complex(*row["estimated_coherence"])) > row["coherence_radius"]
            for row in pair
        ):
            entry["relative_scalar_audit"] = held.shifts(base, pair)
            if mode == "outside":
                assert all(
                    abs(value["phase_shift"] - phase) <= value["phase_radius"]
                    for value in entry["relative_scalar_audit"]["probe_comparisons"]
                )
        result["echo_arms"][label] = entry
    return result


def acquire(archive):
    saved = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, lenders = native.enroll(archive, saved)
    assert excerpts == saved["archive_excerpts"]
    result = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        panels = []
        for booking, (_, target) in zip(
            lenders, (*native.GATES, native.DEGENERATE), strict=True
        ):
            addresses, neighbors = fresh.enroll(excerpts, target)
            params = fresh.appliance(booking[0])
            local = fresh.appliance(addresses["ordered_contacts"][1])[3][:, 0]
            turns = [fresh.appliance(edge)[2] for edge in addresses["ordered_contacts"]]
            clock = handed.independent_clock(rng, params[1], params[2][1])
            geometry = {
                "contour": addresses,
                "independent_gateway_clocks": clock,
                "source_arms": {},
            }
            for label, stock in (
                ("oriented", local),
                ("reversed", local.conj()),
                ("archive_raw", neighbors[0]),
            ):
                geometry["source_arms"][label] = compare(
                    rng, params, [stock, neighbors[1]], turns, clock
                )
            panels.append(geometry)
        result.append({"seed": seed, "links": panels})
    return {
        "native_refund_tape_fields": [
            "opening_sign",
            "copied_signs_3",
            "returned_scratch_signs_3",
            "address_pre_refund",
            "refund_sign_or_no_offer",
            "address_post_refund",
        ],
        "design_sha256": digest(HERE / "DESIGN.md"),
        "oriented_source_sha256": digest(held.RECEIPT),
        "lender_archive_sha256": digest(native.RECEIPT),
        "starts_per_bank": SHOTS,
        "stations": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the sparse formation archive")
    result = acquire(args.archive)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Source echo replay differs from the saved receipt")
    for station in result["stations"]:
        for link in station["links"][:2]:
            chapter = link["source_arms"]["oriented"]["echo_arms"]
            for name, row in chapter.items():
                print(
                    name,
                    row["source_and_tape_return"][0]["computed_tape_and_source_return"],
                    row["readouts"][0]["computed_coherence"],
                    row["cold_work_and_refund"]["observed_spectral_sums"],
                )


if __name__ == "__main__":
    main()
