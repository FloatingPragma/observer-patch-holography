"""Compare held source, cooldown and correlation records on one archive tape."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..interacting_link import measure as link
from ..interacting_link import transported_discharge as transport
from ..lean_10m_evidence import retained_colour_bypass as bypass
from ..ranged_extraction import __main__ as ranged

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
DELAYS = (0, 1, 8, 32, 128, 512)
TAPS = 4
STARTS = 2**42
SEEDS = (22901, 22907)
EPS = 1e-11
NAMES = ("coherent", "copied", "parked")
RUNGS = np.arange(3)


def endpoint_turns(row, port, dial, start):
    """Consume this observer's incident signed bookings in the posted order."""
    tape = np.frombuffer(bytes.fromhex(row["banks_hex"]), dtype="u1").reshape(1000, 33)
    internal = list(link.route.archive.law.LABELLING)
    external = {
        30 + j: pair for j, (slot, pair) in enumerate(row["gateways"]) if slot == port
    }
    active = {j: edge for j, edge in enumerate(internal) if port in edge}
    clock = np.eye(3, dtype=complex)
    events = []
    stops = {0: clock.copy()}
    for at in range(start, start + max(DELAYS)):
        order = sorted(active, reverse=bool(at % 2))
        for j in (*order, *sorted(external)):
            edge = active[j] if j in active else external[j]
            mask = int(tape[at, j])
            physical = link.face.sim.rotation(*edge, mask.bit_count())
            np.testing.assert_allclose(physical[:3, 3:], 0, atol=EPS)
            turn = dial.conj().T @ physical[3:, 3:] @ dial
            clock = turn @ clock
            events.append((at + 1, j, mask))
        elapsed = at + 1 - start
        if elapsed in DELAYS:
            np.testing.assert_allclose(clock @ clock.conj().T, np.eye(3), atol=EPS)
            u, _, vh = np.linalg.svd(clock)
            stops[elapsed] = u @ vh
            np.testing.assert_allclose(stops[elapsed], clock, atol=EPS, rtol=0)
    return stops, events


def cooldown_paths(taps):
    """Each branch records all signs, all receiving rungs and the donor."""
    calibrator = link.I3
    calibrations = []
    for k, sign in product(RUNGS, link.SIGNS):
        out = link.booking(
            np.outer(calibrator[k], calibrator[0]), (0, 1), sign, calibrator
        )
        p = abs(out) ** 2
        assert np.sum(p[np.indices((3, 3)).sum(axis=0) != k]) == 0
        calibrations.append(p)
    # Every resolved final pair of local rung reads has exactly one input total.
    after = []
    for initial in RUNGS:
        words = {(initial, (), ()): 1.0}
        for _ in range(taps):
            expanded = {}
            for (donor, signs, stores), probability in words.items():
                for i, channel in enumerate(calibrations[2 * donor : 2 * donor + 2]):
                    for left, right in np.argwhere(channel > 0):
                        path = (int(left), (*signs, i), (*stores, int(right)))
                        expanded[path] = probability * channel[left, right]
            words = expanded
        assert sum(words.values()) == 1
        for left, signs, stores in words:
            assert left + sum(stores) == initial
        after.append(words)
    return after


def hold(pair, left, right):
    return np.einsum("ia,jb,abk->ijk", left, right, pair, optimize=True)


def tagged(wave, left, right):
    """Four separately read conjugate bases, with the phase reference enrolled."""
    source_reference = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
    axes = link.route.archive.colour.AXES
    probs = [
        np.sum(
            abs(
                hold(
                    wave,
                    (left @ basis).conj().T,
                    (right @ source_reference.T @ basis.conj()).conj().T,
                )
            )
            ** 2,
            axis=-1,
        )
        for basis in axes
    ]
    expected = (sum(np.trace(p) for p in probs) - 1) / 3
    return probs, expected


def prefix(source, settings, frames, dial, move):
    before, per_word, upper = transport.arrival(source, settings, frames, dial)
    probabilities = np.repeat(per_word * np.asarray(upper) / 16, 4)
    return np.r_[
        before,
        16 * per_word - probabilities.sum(),
        probabilities.sum() * (1 - move),
        probabilities * move,
    ]


def bounds(value, n, width):
    error = radius(n, width=width)
    return [float(value - error), float(value + error)]


def deposit(rng, pre, prep, joint, tags, paths):
    original = counts(rng, pre, STARTS)
    n = int(original[5:].sum())
    frozen = counts(rng, prep, n)
    separate = counts(rng, joint, n)
    calorimeter = counts(rng, joint, n)
    assert np.max(abs(calorimeter - separate)) / n < 2 * radius(n)
    label_rows = [[a, b] for a, b in np.ndindex(3, 3)]
    stations = []
    cooled_rungs = residual_rungs = 0
    negative_count = 0
    for a, b in label_rows:
        words = [
            (left, right, pa * pb)
            for left, pa in paths[a].items()
            for right, pb in paths[b].items()
        ]
        bank = counts(rng, [v for _, _, v in words], int(calorimeter[a, b]))
        stations.append(bank.tolist())
        for (left, right, _), repeats in zip(words, bank, strict=True):
            remains = left[0] + right[0]
            gained = sum(left[2]) + sum(right[2])
            assert remains + gained == a + b
            cooled_rungs += int(repeats) * gained
            residual_rungs += int(repeats) * remains
            negative_count += int(repeats) * (sum(left[1]) + sum(right[1]))
    # Each independent preparation uses the same original-start census law.
    tag_counts = [counts(rng, p, n) for p in tags]
    # The aggregate radius uses the two local bounded means in the same bank.
    energies = RUNGS[:, None] + RUNGS[None, :]
    energy = np.sum(separate * energies) / n
    prepared = np.sum(frozen * energies) / n
    assert prepared == 1
    assert cooled_rungs + residual_rungs == int(np.sum(calorimeter * energies))
    assert abs(energy - np.sum(joint * energies)) < radius(n, width=4)
    product_rungs = np.sum(separate * (RUNGS[:, None] * RUNGS[None, :])) / n
    fidelity = (sum(np.trace(p) for p in tag_counts) / n - 1) / 3
    return {
        "original_stops_and_received_prefixes": original.tolist(),
        "independent_preparation_rungs": frozen.tolist(),
        "independent_held_joint_rungs": separate.tolist(),
        "cooldown_joint_rungs_from_final_ledger": calorimeter.tolist(),
        "cooldown_path_counts_by_rung_pair": stations,
        "cooldown_captured_rungs": cooled_rungs,
        "cooldown_residual_rungs": residual_rungs,
        "cooldown_negative_signs": negative_count,
        "recover_reserve_net_rungs": 0,
        "dump_reserve_debit_rungs": negative_count,
        "cooldown_sign_debit_interval": bounds(negative_count / n, n, 2 * TAPS),
        "independent_pair_analyzers": [bank.tolist() for bank in tag_counts],
        "held_minus_prepared_matter_interval": bounds(energy - prepared, n, 4),
        "joint_rung_product_interval": bounds(product_rungs, n, 4),
        "trace_pair_fidelity_interval": bounds(fidelity, n, 4 / 3),
    }


def deposit_menu(
    source, settings, frames, dial, first_turns, second_turns, pair, paths, placement
):
    copies = pair * np.eye(3)[None, :, :]
    roots = {"coherent": pair, "copied": copies, "parked": pair}
    prepared = np.sum(abs(pair) ** 2, axis=-1)
    admitted = 1.0 if placement == "near" else 1.0 - 0.5**ranged.CAP
    pre = prefix(source, settings, frames, dial, admitted)
    energies = RUNGS[:, None] + RUNGS[None, :]
    panels = {}
    for elapsed in DELAYS:
        laws = {}
        for arm in NAMES:
            identity = np.eye(3)
            turns = (
                (first_turns[elapsed], second_turns[elapsed])
                if arm != "parked"
                else (identity, identity)
            )
            wave = hold(roots[arm], *turns)
            held = np.sum(abs(wave) ** 2, axis=-1)
            assert abs(held.sum() - 1) < EPS
            tags, predicted = tagged(wave, *turns)
            assert abs(predicted - (1 / 3 if arm == "copied" else 2 / 3)) < EPS, (
                elapsed,
                arm,
                predicted,
            )
            phase = np.exp(2j * np.pi / 3)
            np.testing.assert_allclose(
                np.sum(abs(phase * wave) ** 2, axis=-1), held, atol=EPS
            )
            labs = [
                deposit(
                    np.random.default_rng(
                        [seed, elapsed, NAMES.index(arm), int(placement == "far")]
                    ),
                    pre,
                    prepared,
                    held,
                    tags,
                    paths,
                )
                for seed in SEEDS
            ]
            laws[arm] = {
                "probabilities": held,
                "expected_material_holding_work_in_rungs": float(
                    np.sum(held * energies) - 1
                ),
                "work_and_pair_records": labs,
            }
        coherent, copied = [laws[a]["probabilities"] for a in ("coherent", "copied")]
        for axis in (0, 1):
            np.testing.assert_allclose(
                coherent.sum(axis=axis), copied.sum(axis=axis), atol=EPS
            )
        assert abs(np.sum((coherent - copied) * energies)) < EPS
        panels[str(elapsed)] = {
            "resolved_joint_rung_total_variation": float(
                np.abs(coherent - copied).sum() / 2
            ),
            "resolved_joint_rung_product_difference": float(
                np.sum((coherent - copied) * RUNGS[:, None] * RUNGS[None, :])
            ),
            "paired_station_differences": [
                compare_station(a, b)
                for a, b in zip(
                    laws["coherent"]["work_and_pair_records"],
                    laws["copied"]["work_and_pair_records"],
                    strict=True,
                )
            ],
            "arms": {
                name: {**arm, "probabilities": arm["probabilities"].round(14).tolist()}
                for name, arm in laws.items()
            },
        }
    return panels


def compare_station(a, b):
    def difference(key):
        x, y = a[key], b[key]
        return [x[0] - y[1], x[1] - y[0]]

    work = difference("held_minus_prepared_matter_interval")
    switch = difference("cooldown_sign_debit_interval")
    assert work[0] <= 0 <= work[1]
    assert switch[0] <= 0 <= switch[1]
    return {
        "holding_work_rungs": work,
        "cooldown_dump_rungs": switch,
        "joint_rung_product": difference("joint_rung_product_interval"),
    }


def centre_check(pair, left, right):
    """Compare the actual held half and a neutral stock on the same hand."""
    wave = hold(pair, left, right).reshape(3, -1)
    held = wave @ wave.conj().T
    blank = np.diag([1.0, 0.0, 0.0])
    _, grid = bypass.cartan_grant(bypass.native_grid_hand())
    centre = np.exp(2j * np.pi / 3) * np.eye(3)
    instruments = {"exact_centre_control": centre, "registered_near_centre": grid}
    outcomes = {}
    for label, intervention in instruments.items():
        readings = {}
        for source, material in (("held_half", held), ("neutral_stock", blank)):
            phase = np.trace(intervention @ material)
            readings[source] = [(1 + phase.real) / 2, (1 - phase.imag) / 2]
        if label == "exact_centre_control":
            np.testing.assert_allclose(
                readings["held_half"], readings["neutral_stock"], atol=EPS
            )
        outcomes[label] = readings
    return outcomes


def acquire():
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, meter, preparation = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(preparation)
    pair = link.booking(np.outer(link.I3[0], link.I3[1]), (0, 1), -1, preparation[-1])
    pair = pair[..., None] / np.sqrt(admission)
    transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, move_book = ranged.enrolled_graph(source)
    ranged.certify_move((near[1], far[1]))
    archive = link.route.archive
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    by_owner = {int(row["owner"]): row for row in data["excerpts"]}
    paths = cooldown_paths(TAPS)
    ranged.verify_switch(2 * TAPS)
    settings = dict(settings)
    joins = {}
    for placement, site in (("near", near), ("far", far)):
        first, first_tape = endpoint_turns(by_owner[site[0]], site[1], dial, start)
        second, second_tape = endpoint_turns(by_owner[home[0]], home[1], dial, start)
        joins[placement] = {
            "half_return_ticks": 2 if placement == "near" else 3,
            "endpoints": [site, home],
            "endpoint_booking_tapes": [first_tape, second_tape],
            "centre_bypass_at_128_sweeps": centre_check(pair, first[128], second[128]),
            "arms_by_wait_sweeps": deposit_menu(
                source, settings, frames, dial, first, second, pair, paths, placement
            ),
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source_excerpt_sha256": digest(archive.RECEIPT),
        "range_trace_sha256": digest(ranged.RECEIPT),
        "first_wait_sweep_after": start,
        "recorded_move_book": move_book,
        "original_starts": STARTS,
        "original_prefix_stop_order": [
            "reference_or_face",
            "route_stay",
            "link_refused",
            "lower_rung",
            "held_placement_refused",
        ],
        "prefix_order_route_gateway_meter": [
            [*word, left, right]
            for word in link.route.SIGNS
            for left, right in product(link.SIGNS, repeat=2)
        ],
        "cooldown_path_order_by_incoming_rung": [list(group) for group in paths],
        "axes_in_cooldown_path": [
            "residual_rung",
            "successive_signs_plus0",
            "successive_store_rungs",
        ],
        "clocks": [
            {
                "matter": link.reset.clock(np.random.default_rng([seed, 801]), gap),
                "sign": link.reset.clock(
                    np.random.default_rng([seed, 802]), link.reset.GAP
                ),
            }
            for seed in SEEDS
        ],
        "placements": joins,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire()
    text = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text)
    elif RECEIPT.read_text() != text:
        raise ValueError("Held-work replay differs from the receipt")
    for name, placement in data["placements"].items():
        print(
            name,
            [
                (delay, p["resolved_joint_rung_total_variation"])
                for delay, p in placement["arms_by_wait_sweeps"].items()
            ],
        )


if __name__ == "__main__":
    main()
