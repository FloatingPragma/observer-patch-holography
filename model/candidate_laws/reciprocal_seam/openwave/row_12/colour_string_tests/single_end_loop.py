"""Move one sharp fractional delivery beyond an enrolled material loop and compare both ends."""

import argparse
from collections import defaultdict
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .loop_return import (
    ARCHIVE,
    CELL_SEAMS,
    DONOR,
    EXPECTED_MANIFEST,
    HERE,
    HOME_ROW,
    RELEASE,
    RUN,
    SHOTS,
    chart_register,
    chart_schedule,
    check,
    compile_colour,
    inputs,
    internal_path,
    material_product,
    read_banks,
    repair_terms,
    rounded,
    swap_term,
)

OWNERS = (DONOR, HOME_ROW, 48006007, 48005995, 48005996)
SEED = 2026120384
PLANS = (
    "idle",
    "deposited_grants",
    "direct_pointed",
    "imposed_plus_centre",
    "imposed_minus_centre",
)


def gateway(chart, arrays, a, b):
    slot = next(i for i in range(3) if chart.follow(a, i)[0] == b)
    _, back = chart.follow(a, slot)
    x, y = arrays["rows.u8"][a], arrays["rows.u8"][b]
    mouths = arrays["ports.u8"]
    px, py = int(x[4 + slot]), int(y[4 + back])
    check(
        px >> 4 == py >> 4 and (px & 3) == (py >> 2 & 3) and (py & 3) == (px >> 2 & 3),
        "Primary copies disagree",
    )
    booked = (
        int(x[24])
        if x[22] == 1 and x[23] == slot
        else int(y[24]) ^ 1
        if y[22] == 1 and y[23] == back
        else None
    )
    return dict(
        owner=a,
        peer=b,
        mouth=int(mouths[a, slot]),
        arrival_mouth=int(mouths[b, back]),
        slot=slot,
        back=back,
        primary_word=px,
        facing_primary_word=py,
        enrolled=bool(x[7] & 1 << slot and y[7] & 1 << back),
        signed_booked_chart_if_measured=booked,
    )


def region(chart, arrays, centers):
    faces = {chart.face(r, s) for r in centers for s in range(3)}
    for _ in range(16):
        boundary = {
            (r, s)
            for face in faces
            for r, s in face
            if chart.face(*chart.follow(r, s)) not in faces
        }
        refused = {
            (r, s)
            for r, s in boundary
            if not gateway(chart, arrays, r, chart.follow(r, s)[0])["enrolled"]
        }
        if not refused:
            break
        faces.update(chart.face(*chart.follow(r, s)) for r, s in refused)
    check(not refused, "Unclosed boundary")
    by_owner = dict(boundary)
    check(len(by_owner) == len(boundary), "Boundary has a repeated owner")
    dock = min(by_owner.keys() - set(OWNERS))
    hops = []
    owner = dock
    while owner not in {h["owner"] for h in hops}:
        peer, _ = chart.follow(owner, by_owner[owner])
        hops.append(gateway(chart, arrays, owner, peer))
        owner = peer
    check(
        owner == dock and len(hops) == len(boundary), "Boundary has disconnected cycles"
    )
    lifted = []
    for i, h in enumerate(hops):
        lifted.extend(
            (h["owner"], p)
            for p in internal_path(hops[i - 1]["arrival_mouth"], h["mouth"])
        )
    offset = lifted.index((dock, hops[0]["mouth"]))
    lifted = lifted[offset:] + lifted[:offset]
    check(len(set(lifted)) == len(lifted), "Circuit revisits a matter port")
    interior = sorted({r for f in faces for r, s in f} - by_owner.keys())
    cut = [
        (r, chart.follow(r, s)[0])
        for r in interior
        for s in range(3)
        if chart.follow(r, s)[0] not in interior
    ]
    return dict(
        faces=len(faces),
        strictly_inside=interior,
        cuts=cut,
        owner_hops=hops,
        lifted_ports=lifted,
    )


def separating_route(chart, arrays):
    gateways = [gateway(chart, arrays, a, b) for a, b in zip(OWNERS, OWNERS[1:])]
    check(
        all(h["enrolled"] and h["primary_word"] >> 4 in (0, 1) for h in gateways),
        "Separation gateway unavailable",
    )
    check(
        gateways[0]["signed_booked_chart_if_measured"] == 31
        and all(h["signed_booked_chart_if_measured"] is None for h in gateways[1:]),
        "Changed production bookings",
    )
    lift = [(DONOR, gateways[0]["mouth"])]
    for h in gateways:
        lift.extend((h["owner"], p) for p in internal_path(lift[-1][1], h["mouth"])[1:])
        lift.append((h["peer"], h["arrival_mouth"]))
    check(len(set(lift)) == len(lift), "Separating path repeats a physical port")
    return gateways, lift


def stage_swaps(ring, transit):
    # Every overlap with the sharp exchange corridor initially carries a neutral pilot.
    # Find distinct physically adjacent reserves for the colour bank, away from both routes.
    taken = set(transit) | set(ring)
    missing = sorted(set(transit) & set(ring))

    def select(i, used):
        if i == len(missing):
            return []
        a, p = missing[i]
        for q in range(12):
            spare = (a, q)
            if (
                tuple(sorted((p, q))) not in CELL_SEAMS
                or spare in taken
                or spare in used
            ):
                continue
            rest = select(i + 1, used | {spare})
            if rest is not None:
                return [(missing[i], spare), *rest]
        return None

    result = select(0, set())
    check(result is not None, "Not enough adjacent off-route pilot reserves")
    return result


def apply_exchange(stocks, records, a, b):
    step = swap_term(stocks[a], stocks[b])
    check(step.amplitude == 1, "Unexpected custody phase")
    stocks[a], stocks[b] = step.left, step.right
    records[a, b] += step.flux
    records[b, a] -= step.flux


def experiment_environment(region, transit, stage, source):
    # Each basis word of the independent circulating probe and source is checked
    # separately. Their joint basis comparison extends linearly to a held reference.
    ring = region["lifted_ports"]
    exterior = {}
    snapshots = None
    for tag in (1, 2, 3):
        for emitted in (1, 2, 3):
            stocks = dict.fromkeys(ring, 1)
            stocks.update(dict.fromkeys(transit, 4))
            stocks.update({spare: 1 for _, spare in stage})
            stocks[transit[0]] = emitted
            stocks[ring[0]] = tag
            initial = stocks.copy()
            records = defaultdict(int)
            for edge, (a, b) in enumerate(zip(transit, transit[1:])):
                if edge == 0 and not source:
                    continue
                apply_exchange(stocks, records, a, b)
            expected = initial.copy()
            if source:
                expected[transit[0]], expected[transit[-1]] = 4, emitted
            check(
                stocks == expected,
                "The two changed endpoints or spectator stocks disagree",
            )
            # Fresh inverse copy checks that every exterior/internal pointer returns.
            inverse_stocks = stocks.copy()
            inverse_flux = records.copy()
            for edge, (a, b) in enumerate(reversed(list(zip(transit, transit[1:])))):
                if edge == len(transit) - 2 and not source:
                    continue
                apply_exchange(inverse_stocks, inverse_flux, b, a)
            check(
                inverse_stocks == initial and not any(inverse_flux.values()),
                "Inverse separation failed",
            )
            # Cut readers compare signed pointers at the owners immediately inside.
            exterior = {
                (a[0], b[0]): v for (a, b), v in records.items() if a[0] != b[0]
            }
            cut_readings = [exterior.get(tuple(edge), 0) for edge in region["cuts"]]
            for a, b in stage:
                check(
                    stocks[a] == 4 and stocks[b] == 1,
                    "Staging would overwrite an endpoint",
                )
                apply_exchange(stocks, records, a, b)
            staged = stocks.copy()
            staged_flux = records.copy()
            for direction in (1, -1):
                route = ring if direction == 1 else [ring[0], *ring[:0:-1]]
                for a, b in zip(route, route[1:] + route[:1], strict=True):
                    (quiet,) = repair_terms(stocks[a], stocks[b])
                    check(
                        quiet.amplitude == 1
                        and quiet.flux == 0
                        and quiet.collar is None,
                        "Pilot primary reveals the route",
                    )
                    apply_exchange(stocks, records, a, b)
                check(
                    stocks == staged
                    and all(v == staged_flux.get(k, 0) for k, v in records.items()),
                    "Colour tour leaves a material or field record",
                )
            current = [cut_readings, sum(cut_readings)]
            if snapshots is not None:
                check(
                    current == snapshots,
                    "Internal colour labels changed perimeter readings",
                )
            snapshots = current
    return dict(
        cut_outward_differences_thirds=snapshots[0],
        cut_sum_thirds=snapshots[1],
        inverse_cut_sum_thirds=0,
        signed_nonzero_exterior_writes=[
            [a, b, v] for (a, b), v in sorted(exterior.items()) if v
        ],
    )


def primary_pointers(arrays, gate):
    return [
        int(arrays["electric.i8"][gate["owner"], gate["slot"]]),
        int(arrays["electric.i8"][gate["peer"], gate["back"]]),
    ]


def readable_inventory(chart, arrays, initial, source_writes, expected):
    # Absorb a peer whenever a cut would need an absent pointer. This is
    # the smallest superset closed across these undirected missing links.
    owners = set(initial)
    while True:
        crossings = []
        missing = set()
        for a in sorted(owners):
            for s in range(3):
                b, _ = chart.follow(a, s)
                if b in owners:
                    continue
                gate = gateway(chart, arrays, a, b)
                pointers = primary_pointers(arrays, gate)
                if not gate["enrolled"] or -128 in pointers:
                    missing.add(b)
                    continue
                check(sum(pointers) == 0, "Archived cut pointers fail reciprocity")
                delta = source_writes.get((a, b), 0)
                check(
                    source_writes.get((b, a), 0) == -delta,
                    "Fresh cut pointers fail reciprocity",
                )
                crossings.append(
                    dict(
                        inner=a,
                        outer=b,
                        inner_slot=s,
                        outer_slot=gate["back"],
                        archived_primary_thirds=pointers,
                        replica_before_and_parked_thirds=pointers,
                        replica_after_thirds=[pointers[0] + delta, pointers[1] - delta],
                        replica_inverse_thirds=pointers,
                        change_thirds=[delta, -delta],
                    )
                )
        if not missing:
            break
        owners.update(missing)
    check(
        set(initial) & {DONOR, OWNERS[-1]} == owners & {DONOR, OWNERS[-1]},
        "Electric cut expansion crossed an endpoint",
    )
    turn = sum(c["change_thirds"][0] for c in crossings)
    check(
        turn == expected,
        "Complete electric pointer readings changed the signed fraction",
    )
    return dict(
        owners=sorted(owners),
        absorbed_missing_pointer_neighbours=sorted(owners - set(initial)),
        crossings=crossings,
        change_thirds=turn,
        parked_change_thirds=0,
        inverse_change_thirds=0,
    )


def run(archive):
    chart, arrays, _, witness_digest = inputs(archive)
    group, rotations, chart_digest = chart_register()
    pulse, _ = compile_colour([2 * np.pi / 3, 2 * np.pi / 3, -4 * np.pi / 3])
    gates, transit = separating_route(chart, arrays)
    apertures = (
        ("donor_star", [DONOR], -1),
        ("original_outer", [DONOR, HOME_ROW], -1),
        ("receiver_star", [OWNERS[-1]], 1),
        ("whole_pair", list(OWNERS), 0),
    )
    rng = np.random.default_rng(SEED)
    radius = sqrt(
        np.log(2 * 3 * len(apertures) * 2 * 2 * len(PLANS) / 0.01) / (2 * SHOTS)
    )
    panel = []
    for name, centers, expected in apertures:
        reg = region(chart, arrays, centers)
        hops = reg["owner_hops"]
        ring = reg["lifted_ports"]
        check(
            not {DONOR, OWNERS[-1]} & {h["owner"] for h in hops},
            "The closed probe visits a changed endpoint",
        )
        stage = stage_swaps(ring, transit)
        source = experiment_environment(reg, transit, stage, True)
        blank = experiment_environment(reg, transit, stage, False)
        electric_readers = []
        source_writes = {
            (a, b): w for a, b, w in source["signed_nonzero_exterior_writes"]
        }
        for (a, b), reading in zip(
            reg["cuts"], source["cut_outward_differences_thirds"], strict=True
        ):
            receipt = gateway(chart, arrays, a, b)
            check(
                source_writes.get((b, a), 0) == -reading, "Facing cut pointer disagrees"
            )
            traversed = any({a, b} == {h["owner"], h["peer"]} for h in gates)
            check(
                (not reading or receipt["enrolled"]) and (traversed or reading == 0),
                "A changed electric cut crosses an unprepared route",
            )
            electric_readers.append(
                dict(
                    inner=a,
                    outer=b,
                    inner_slot=receipt["slot"],
                    outer_slot=receipt["back"],
                    mutually_enrolled_material_primary=receipt["enrolled"],
                    material_primary_status=receipt["primary_word"] >> 4,
                    archived_primary_pointer_bytes=primary_pointers(arrays, receipt),
                    separating_cohort_traverses=traversed,
                    source_outward_thirds=reading,
                    source_facing_thirds=-reading,
                    parked_outward_thirds=0,
                    parked_facing_thirds=0,
                )
            )
        check(
            source["cut_sum_thirds"] == expected and blank["cut_sum_thirds"] == 0,
            "The measured enclosed fraction is wrong",
        )
        complete_cut = readable_inventory(
            chart, arrays, reg["strictly_inside"], source_writes, expected
        )
        charts = chart_schedule(hops, arrays, group)
        measurements = []
        for setting in PLANS:
            operations = {}
            for h, c in zip(hops, charts, strict=True):
                word = (
                    c["booked_signed_word"]
                    if setting == "deposited_grants"
                    else c["pointed_signed_word"]
                    if setting == "direct_pointed"
                    else None
                )
                if setting == "direct_pointed":
                    check(word is not None, "Unmeasured ambiguous chart")
                if word is not None:
                    operations[h["owner"], h["peer"]] = rotations[word]
            if setting.startswith("imposed_"):
                h = hops[0]
                operations[h["owner"], h["peer"]] = (
                    pulse if setting == "imposed_plus_centre" else pulse.conj().T
                )
            for direction in (1, -1):
                route = ring if direction == 1 else [ring[0], *ring[:0:-1]]
                banks = []
                for prep, w in (
                    ("booked_then_continued", source["cut_sum_thirds"]),
                    ("booked_transfer_parked", blank["cut_sum_thirds"]),
                ):
                    amplitude = np.trace(material_product(route, operations)) / 3
                    banks.append(
                        dict(
                            preparation=prep,
                            cut_thirds=w,
                            **read_banks(amplitude, rng, radius),
                        )
                    )
                diff = np.asarray(banks[0]["measured_XY"]) - banks[1]["measured_XY"]
                measures = dict(
                    setting=setting,
                    direction=direction,
                    samples=banks,
                    theoretical_source_minus_blank_XY=rounded(
                        complex(*banks[0]["predicted_XY"])
                        - complex(*banks[1]["predicted_XY"])
                    ),
                    measured_source_minus_blank_XY=np.round(diff, 12).tolist(),
                )
                measurements.append(measures)
        panel.append(
            dict(
                name=name,
                **reg,
                stage_pairs=stage,
                electric_cut_readers=electric_readers,
                fully_readable_electric_inventory=complete_cut,
                chart_frames=charts,
                source=source,
                blank=blank,
                samples=measurements,
            )
        )
    return dict(
        schema="oph.rs.single-end-colour-return.v1",
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        registered_neutral_reference_cut_sha256=witness_digest,
        chart_menu_sha256=chart_digest,
        source_gateways=gates,
        separating_ports=transit,
        shots_per_independent_bank=SHOTS,
        seed=SEED,
        apertures=panel,
        single_owner_electric_cuts=[
            readable_inventory(chart, arrays, [owner], source_writes, reading)
            for owner, reading in [(DONOR, -1), (OWNERS[-1], 1)]
        ],
        simultaneous_99_probability_radius=round(radius, 10),
        simultaneous_99_difference_XY_radius=round(4 * radius, 10),
        scope=[
            "All material probe gateways are mutually enrolled. Some links of the initial electric inventory cut carry the archive's missing pointer byte (-128) at both ends. Only their unchanged difference follows from the preparation. Separate complete electric cuts absorb each missing neighbour, preserving endpoint membership. On these cuts and on each individual endpoint's three-seam cut the archive supplies mutually enrolled reciprocal electric pointers on every seam. The fresh replicas use those archived sharp pointers as their common reference; the detector tabulates both outward and facing values before, after, and after inversion.",
            "The first colour delivery is replayed on the archived grant; the following three external gateways and six internal idle swaps are a commissioned continuation on authenticated geometry. All nine source/probe colour inputs give the same signed cut readings. The blank parks the first transfer then executes the same remaining swaps. An independent inverse copy restores every electric difference and both original materials.",
            "Each material ring closes along mutually enrolled gateways and real internal cell edges. Neither fractional endpoint lies on any probe route. The probe bank shares a conjugate reference with its docked stock. Sorted adjacent off-route spare pilots supply any neutral ring ports after the carrier has passed. All staging is internal to a single owner and preserves the previously written fields on every external link. Other bank pilots are identical red stocks without independent which-way records.",
            "The phase banks commission coherent passage versus a parked original, matching the clock and gate schedule with no retained route marker. Measurements are simulated on freshly prepared copies. The archived source did not perform the continuation or the full material loops. Direct pointed charts on unbooked seams are declared active apparatus. None of the material circuits is a supplied dual colour connection.",
            "The reported electric sums are signed changes relative to the common prepared reference. The source and blank use the same initial materials and sensor but carry distinct physical electric records after separation. Each individual's two Ramsey branches share all of those exterior records. The independent probe is physically routed on identical apparatus in both preparations.",
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    target = HERE / "single-end-loop.json"
    raw = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.verify:
        check(raw == target.read_text(), "Single-end replay changed")
    else:
        target.write_text(raw)
    for face in result["apertures"]:
        print(
            face["name"],
            face["faces"],
            len(face["owner_hops"]),
            len(face["lifted_ports"]),
            face["source"]["cut_sum_thirds"],
            next(
                r["samples"][0]["predicted_XY"]
                for r in face["samples"]
                if r["setting"] == "deposited_grants"
            ),
        )
