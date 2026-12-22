"""Replay source-sensitive native sign projections with a fixed held work word."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..native_centre_composition import __main__ as composition

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
ECHO, LINK, RANGE, HOLD = (
    composition.ECHO,
    composition.LINK,
    composition.RANGE,
    composition.HOLD,
)
STARTS = 2**57
WAIT = 128
SEEDS = (229109, 229111)
SIGNS = (1, -1)
MARKED, CLEAR = 1, 0
CONTROLS = {
    "marked": (MARKED, 0, True, False),
    "clear_matched_work": (CLEAR, 0, True, False),
    "clear_posted_work": (CLEAR, 0, True, True),
    "orthogonal_marked_standard": (MARKED, 2, True, False),
    "one_contact": (MARKED, 0, False, False),
}


def link_lines(source, standard, sign, physical, live):
    initial = np.zeros((6, 6), dtype=complex)
    initial[source, standard] = 1
    parked = initial / np.sqrt(2)
    if not live:
        return parked, parked, abs(parked) ** 2
    projected = LINK.booking(initial, (0, 1), sign, physical)
    np.testing.assert_allclose(
        projected, (initial + sign * initial.T) / 2, atol=ECHO.TOL
    )
    mixed = (abs(initial) ** 2 + abs(initial.T) ** 2) / 4
    return projected, parked, mixed


def contact(role, standard, live, physical):
    paths = []
    sensed, parked, control = [], [], []
    for branch, original in enumerate(ECHO.INPUTS):
        one, two = [3 * role + original[i] for i in (0, 2)]
        anchor = 3 * MARKED + standard
        for s, t in product(SIGNS, repeat=2):
            a, p, c = link_lines(one, anchor, s, physical, True)
            b, q, d = link_lines(two, anchor, t, physical, live)
            support_a = np.argwhere((abs(a) + abs(p) + c) > 0)
            support_b = np.argwhere((abs(b) + abs(q) + d) > 0)
            for (f, g), (h, i) in product(support_a, support_b):
                assert f % 3 + g % 3 == one % 3 + standard
                assert h % 3 + i % 3 == two % 3 + standard
                assert f // 3 + g // 3 == h // 3 + i // 3 == role + MARKED
                paths.append((branch, s, t, int(f), int(g), int(h), int(i)))
                sensed.append(a[f, g] * b[h, i] / np.sqrt(2))
                parked.append(p[f, g] * q[h, i] / np.sqrt(2))
                control.append(c[f, g] * d[h, i] / 2)
    signal, idle, fair = np.array(sensed), np.array(parked), np.array(control)
    assert np.max(abs(signal.imag)) < ECHO.TOL and np.max(abs(idle.imag)) < ECHO.TOL
    np.testing.assert_allclose(
        [np.sum(abs(signal) ** 2), np.sum(abs(idle) ** 2), fair.sum()], 1
    )
    return paths, signal, idle, fair


def thermal_hold(turns):
    transmitted = abs(ECHO.finished(turns)) ** 2
    ready = np.array(
        [np.flatnonzero(np.all(ECHO.RUNGS == x, axis=1))[0] for x in ECHO.INPUTS]
    )
    origins = np.arange(2)
    np.testing.assert_allclose(
        transmitted[origins, ready], transmitted[0, ready[0]], atol=ECHO.TOL
    )
    ok = float(transmitted[origins, ready].sum())
    transmitted[origins, ready] = 0
    return np.r_[transmitted.ravel(), ok]


def draw(rng, enroll, prior, law):
    beginnings = [counts(rng, enroll, STARTS) for _ in range(2)]
    batch = [int(x[5:].sum()) for x in beginnings]
    shared = min(batch)
    eligible = int(rng.binomial(shared, 0.5))
    debit_history = counts(rng, prior, eligible)
    ready = int(debit_history[-1])
    assert ready > 0
    observed = np.array([counts(rng, q, ready) for q in law])
    np.testing.assert_allclose(observed / ready, law, rtol=0, atol=radius(ready))
    return {
        "commissioning_counts": [x.tolist() for x in beginnings],
        "unused_slots": [x - shared for x in batch],
        "total_rung_refusals": shared - eligible,
        "held_debit_counts": debit_history.tolist(),
        "contact_counts": observed.tolist(),
    }


def run_contact(arm, config, physical, marked, clear, enroll, index):
    source, standard, live, actual_clear = config
    paths, signal, parked, fair = contact(source, standard, live, physical)
    hold_history = thermal_hold(clear if actual_clear else marked)
    native = ECHO.lamps(signal, parked, ECHO.ANALYZERS)
    true_counts = (abs(signal) ** 2)[None, :]
    half_rule = fair[None, :]
    np.testing.assert_allclose(native[1, 0], native[1, 1], atol=ECHO.TOL)
    laws = {
        "material_only": true_counts,
        "fair_swap_stay": half_rule,
        "native_phase": native,
    }
    if arm in ("marked", "clear_matched_work", "clear_posted_work"):
        for orientation in (1, -1):
            phase = composition.cyclic_address_phase(orientation)
            route = ECHO.lamps(phase * signal, signal, ECHO.ANALYZERS)
            np.testing.assert_allclose(
                route.sum(axis=1),
                np.broadcast_to(true_counts, route.sum(axis=1).shape),
                atol=ECHO.TOL,
            )
            laws[f"cyclic_address_{orientation}"] = route
    accepted = [
        j
        for j, (branch, s, t, a, b, c, d) in enumerate(paths)
        if (s, t) == (1, 1)
        and (a, b, c, d)
        == (
            3 * source + ECHO.INPUTS[branch, 0],
            3 * MARKED + standard,
            3 * source + ECHO.INPUTS[branch, 2],
            3 * MARKED + standard,
        )
    ]
    if arm == "marked":
        np.testing.assert_allclose(true_counts[0, accepted].sum(), 0.25, atol=ECHO.TOL)
        np.testing.assert_allclose(fair[accepted].sum(), 0.125, atol=ECHO.TOL)
    if source == CLEAR or standard == 2:
        np.testing.assert_allclose(
            true_counts[0, accepted].sum(), 0.0625, atol=ECHO.TOL
        )
    excerpt = {}
    for j, seed in enumerate(SEEDS):
        rng = np.random.default_rng([seed, index])
        excerpt[str(j)] = {
            name: draw(rng, enroll, hold_history, law) for name, law in laws.items()
        }
    return {
        "outcomes": paths,
        "same_output_plusplus_indices": accepted,
        "stations": excerpt,
    }


def run():
    context, settings, frames, _, _ = LINK.route.booking_records()
    dial, gap, gateway, meter, prep = LINK.clock_and_bookings(context, settings)
    _, _, admission = LINK.enrolled_link(prep)
    ray = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1]
    ) / np.sqrt(admission)
    ECHO.WORK.transport.verify_herald(ray[..., None], gateway, meter)
    _, home, near, far, start, move = RANGE.enrolled_graph(context)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(x["owner"]): x
        for x in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    fixed_mask = bytes.fromhex(owners[near[0]]["banks_hex"])[33 * (start - 1) + move]
    fixed_edge = LINK.route.archive.law.LABELLING[move]
    assert fixed_mask == 0 and set(fixed_edge) == {near[1], far[1]}
    native = LINK.face.sim.rotation(*fixed_edge, fixed_mask.bit_count())
    np.testing.assert_allclose(native, np.eye(6), atol=ECHO.TOL)
    home_word = ECHO.all_words(owners[home[0]], home[1], dial, start)[WAIT]
    placements = {}
    for idx, site in enumerate((near, far)):
        u = ECHO.all_words(owners[site[0]], site[1], dial, start)[WAIT]
        enroll = HOLD.prefix(
            context, settings, frames, dial, 1 if idx == 0 else 1 - 0.5**RANGE.CAP
        )
        placements[str(idx + 2)] = {
            "endpoints": [site, home],
            "word_hashes": [u[2], home_word[2]],
            "arms": {
                arm: run_contact(
                    arm,
                    form,
                    native,
                    (u[0], home_word[0]),
                    (u[1], home_word[1]),
                    enroll,
                    idx * 100 + j,
                )
                for j, (arm, form) in enumerate(CONTROLS.items())
            },
        }
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "exact_prefix_sha256": digest(composition.registered.OUT),
        "composed_word_sha256": digest(composition.OUT),
        "starts_per_fill": STARTS,
        "seeds": SEEDS,
        "held_sweeps": WAIT,
        "fixed_contact_appointment": [start, move, list(fixed_edge), fixed_mask],
        "held_terminal_words": ECHO.RUNGS.tolist(),
        "held_initial_words": ECHO.INPUTS.tolist(),
        "rung_clock_angle": gap,
        "independent_reference_calibration": [
            reference_clocks(seed, gap) for seed in SEEDS
        ],
        "contact_outcome_axes": [
            "limb",
            "first sign",
            "second sign",
            "first moved",
            "first standard",
            "second moved",
            "second standard",
        ],
        "placements": placements,
    }


def reference_clocks(seed, gap):
    rng = np.random.default_rng([seed, 62])
    return {
        "held_work_angles": [LINK.reset.clock(rng, gap) for _ in range(4)],
        "real_bypass": LINK.reset.clock(rng, 0),
        "positive_cyclic": LINK.reset.clock(rng, 2 * np.pi / 3),
        "negative_cyclic": LINK.reset.clock(rng, -2 * np.pi / 3),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit("Material contact replay differs from the saved receipt")
    print(
        "Verified material return contrast, zero signed cubic, and source-blind cyclic readings."
    )


if __name__ == "__main__":
    main()
