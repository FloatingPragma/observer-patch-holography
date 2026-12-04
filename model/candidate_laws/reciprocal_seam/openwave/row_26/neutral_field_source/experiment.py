"""Weigh a static neutral field source and test its native exterior responses."""

import argparse
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_03.local_clock_fringe.observer_readout import (
    SHOTS,
    sample_clock,
    decode_clock,
)
from ...row_29.finite_pulse import edge, sides, STEP
from ...row_29.spatial_carrier import prepare_wave, source
from ..causal_stationarity.shared_birth_diamond import (
    mounted_rows,
    enrolled_graph,
    inventory,
)
from .closed_loop import store
from ..signed_loop import (
    DEFAULT,
    RELEASE,
    MANIFEST,
    choose_layout,
    check_mount,
    require,
)


HERE = Path(__file__).resolve().parent
HUB = 1557806168
HOME = 1557806150
STEPS = 12
# Independent appointments for the attached local oscillator. All gaps are
# below pi even at its faster frequency. Variation breaks an update-count clock.
APPOINTMENTS = np.cumsum(
    [0, 0.32, 0.55, 0.41, 0.58, 0.33, 0.50, 0.36, 0.46, 0.39, 0.51, 0.34, 0.45]
)
SEED = 202612040267
MARK_INTERVAL = 5


def balanced_source(field, stocks, hubs, neighbors):
    """Install sharp stocks and their measured Gauss-compatible field shift."""
    f, s = deepcopy(field), stocks.copy()
    region = set()
    for hub in hubs:
        leaves = tuple(neighbors(hub).values())
        sites = {hub, *leaves}
        require(
            len(leaves) == 3 and region.isdisjoint(sites),
            "Stars must be complete and disjoint",
        )
        require(
            all(s[a] == 4 for a in sites),
            "Need ordinary neutral singles throughout the source",
        )
        require(
            all(f.read(hub, a) == 0 for a in leaves),
            "An uncontrolled field biases source energy",
        )
        region.update(sites)
        s[hub] = 5
        for colour, a in enumerate(leaves, 1):
            s[a] = colour
            # A new preparation of the existing field, before free release.
            f._put(hub, a, -1)
    require(
        all(v == CHARGE_THIRDS[s[a]] for a, v in f.divergence().items()),
        "Gauss mismatch",
    )
    return f, s


def electric_storage(field, edges):
    return sum((Q(field.read(*e)) ** 2 for e in edges), Q(0)) / 2


def pair_read(chart, neighbors):
    depths = inventory(HUB, neighbors, stop=6)
    nxg = nx.Graph(chart.edges)
    f = ElectricField(chart.edges, faces=chart.faces.values())
    stocks = {a: 4 for a in nxg}
    a, _ = balanced_source(f, stocks, [HUB], neighbors)
    energy = electric_storage(a, chart.edges)
    require(energy == Q(3, 2), "Single source energy changed")
    pairs = []
    harness = []
    for distance in (3, 6):
        available = sorted(
            n
            for n, v in depths.items()
            if v == distance
            and n in nxg
            and len(neighbors(n)) == 3
            and set(neighbors(n).values()) == set(nxg[n])
        )
        require(available, "Missing three-port held probe")
        body = available[0]
        b, _ = balanced_source(f, stocks, [body], neighbors)
        both, s = balanced_source(f, stocks, [HUB, body], neighbors)
        # Reconstruct the shortest path using mounted enrolled ports, with
        # addresses as the deterministic tie break.
        route = [body]
        while route[-1] != HUB:
            n = route[-1]
            route.append(
                min(i for i in neighbors(n).values() if depths.get(i) == depths[n] - 1)
            )
        support = {HUB, body, *neighbors(HUB).values(), *neighbors(body).values()}
        incident = {edge(x, y) for x in support for y in neighbors(x).values()}
        before = {e: both.read(*e) for e in chart.edges}
        quiet = 0
        for x, y in sorted(incident):
            (term,) = repair_terms(s[x], s[y], both.read(x, y))
            require(
                (term.left, term.right) == (s[x], s[y])
                and term.flux == term.prior_flux,
                "A primary write moved the prepared source",
            )
            both.apply_term(x, y, term)
            quiet += 1
        both.step(STEP)
        require(
            all(both.read(*e) == v for e, v in before.items())
            and all(b == 0 for b in both._magnetic.values()),
            "Unforced source radiates",
        )
        cross = (
            electric_storage(both, chart.edges)
            - energy
            - electric_storage(b, chart.edges)
        )
        require(
            cross == 0 and both.enclosed(support) == 0,
            "Separated compact sources interact in the electric ledger",
        )
        info = {
            "test_centre": body,
            "test_leaves": list(neighbors(body).values()),
            "range_enrolled_gates": distance,
            "witness_route": route[::-1],
            "two_source_storage": str(electric_storage(both, chart.edges)),
            "electric_interaction_storage": str(cross),
            "tested_quiet_services": quiet,
        }
        pairs.append(info)
        harness.append(
            {
                "edges": sorted(incident),
                "stocks": {a: s[a] for e in incident for a in e},
                "flux": [[*e, str(before[e])] for e in sorted(incident)],
            }
        )
    return pairs, harness


def trial(
    chart, keys, heads, launch, park_far, field, stocks, routes, *, second_tag=False
):
    active = keys[:-1] if park_far else keys
    probe_chart = replace(chart, faces={k: chart.faces[k] for k in active})
    base = ElectricField(
        chart.edges,
        {e: field.read(*e) for e in chart.edges},
        faces=probe_chart.faces.values(),
    )
    fired = (
        prepare_wave(probe_chart, base, stocks, routes, {keys[launch]: 1})
        if launch is not None
        else base
    )
    traces = []
    for tick in range(STEPS + 1):
        if second_tag and tick == MARK_INTERVAL:
            fired = prepare_wave(probe_chart, fired, stocks, routes, {keys[launch]: -1})
        traces.append(
            [fired.read(*e) for e in heads]
            + [fired._magnetic.get(chart.faces[k], Q(0)) for k in keys]
        )
        if tick < STEPS:
            fired.step(STEP)
    return traces


def difference(a, b):
    return [
        [x - y for x, y in zip(row, base, strict=True)]
        for row, base in zip(a, b, strict=True)
    ]


def clock_panel(schedule, stream):
    rng = np.random.default_rng(SEED + stream)
    hits = sample_clock(rng, schedule)
    elapsed, err = decode_clock(hits)
    require(
        all(abs(elapsed[-1] - schedule[-1]) <= err),
        "Timed return fails ordinary oscillator calibration",
    )
    return {
        "quadrature_hits": hits.tolist(),
        "elapsed_low_high": elapsed[-1].tolist(),
        "simultaneous_error_per_hand": err.tolist(),
        "commanded_exposures": schedule.tolist(),
    }


def run(archive):
    chart, keys, direction, _, wire = choose_layout(archive)
    checked = check_mount(archive, wire)
    row = mounted_rows(archive, 7904)
    neighbors = enrolled_graph(row)
    parked, stocks, routes, _ = source(chart)
    charged, material = balanced_source(parked, stocks, [HUB], neighbors)
    leaves = list(neighbors(HUB).values())
    require(
        {HUB, *leaves}.isdisjoint(chart.faces[keys[0]]),
        "Probe launch overlaps weighed material",
    )
    energy = electric_storage(charged, chart.edges) - electric_storage(
        parked, chart.edges
    )
    require(energy == Q(3, 2), "Wrong measured energy contrast")
    rim0 = chart.faces[keys[0]]
    launch_route = routes[keys[0]][1]
    require(
        launch_route[0] == HOME and set(launch_route) == set(rim0),
        "Different tagged circuit",
    )
    home_seam = (HOME, 1557806151)
    far_seam = (1557806169, 1557806171)
    heads = [home_seam, *direction[:2], far_seam]
    released = prepare_wave(chart, parked, stocks, routes, {keys[2]: 1})
    charged_rows = {}
    native_rows = {}
    for name, field, stock in (
        ("ordinary", parked, stocks),
        ("loaded", charged, material),
        ("released", released, stocks),
    ):
        tagged = {}
        for mark, park_far in (("full", False), ("reflector_parked", True)):
            sham = trial(chart, keys, heads, None, park_far, field, stock, routes)
            wave = trial(chart, keys, heads, 0, park_far, field, stock, routes)
            if not park_far:
                native_rows[name, "no_tag"] = sham
            tagged[mark] = difference(wave, sham)
            native_rows[name, mark] = wave
        tagged["reply"] = difference(tagged["full"], tagged["reflector_parked"])
        paired = trial(
            chart, keys, heads, 0, False, field, stock, routes, second_tag=True
        )
        native_rows[name, "two_marks"] = paired
        tagged["second"] = difference(paired, native_rows[name, "full"])
        charged_rows[name] = tagged
    require(
        charged_rows["ordinary"] == charged_rows["loaded"],
        "Source changes the launched tag",
    )
    raw_change = difference(
        native_rows["released", "no_tag"], native_rows["ordinary", "no_tag"]
    )
    meeting = next(
        t
        for t, r in enumerate(raw_change)
        if r[1] and charged_rows["ordinary"]["full"][t][1]
    )
    require(
        charged_rows["released"] == charged_rows["ordinary"],
        "The released second source changes the differential tag or reflected record",
    )
    release_control = {
        "opened_face": chart.faces[keys[2]],
        "first_joint_response_middle_left_appointment": meeting,
        "middle_left_background_change": str(raw_change[meeting][1]),
        "middle_left_probe_change": str(charged_rows["ordinary"]["full"][meeting][1]),
        "changed_raw_readings": sum(bool(x) for r in raw_change for x in r),
        "readings_per_setting": len(raw_change) * len(raw_change[0]),
        "source_only_raw_changes": [[str(x) for x in r] for r in raw_change],
        "interaction_readings_different": 0,
        "release_storage_increment": str(
            electric_storage(released, chart.edges)
            - electric_storage(parked, chart.edges)
        ),
    }
    panel = charged_rows["ordinary"]
    reply = next(t for t, r in enumerate(panel["reply"]) if r[0] != 0)
    there = next(t for t, r in enumerate(panel["full"]) if r[3] != 0)
    require(0 < there < reply <= STEPS, "Missing outbound or reflected signal")
    second_at = next(t for t, r in enumerate(panel["second"]) if r[3] != 0)
    require(
        second_at == there + MARK_INTERVAL
        and all(
            row == [-x for x in first]
            for row, first in zip(
                panel["second"][MARK_INTERVAL:],
                panel["full"][: STEPS + 1 - MARK_INTERVAL],
                strict=True,
            )
        ),
        "Second mark has a different arrival or shape",
    )
    opposite = difference(
        trial(chart, keys, heads, 2, False, parked, stocks, routes),
        trial(chart, keys, heads, None, False, parked, stocks, routes),
    )
    left = panel["full"][1][1:3]
    right = opposite[1][1:3]
    det = left[0] * right[1] - left[1] * right[0]
    require(det != 0, "The two signed readers cannot resolve which face emitted")
    leaf = leaves[0]
    work = deepcopy(charged)
    s0 = work.read(HUB, leaf)
    term = swap_term(material[HUB], material[leaf], s0)
    work.apply_term(HUB, leaf, term)
    swap_work = electric_storage(work, chart.edges) - electric_storage(
        charged, chart.edges
    )
    require(swap_work == 4 and work.read(leaf, HUB) == -3, "Active work reader failed")
    work.apply_term(HUB, leaf, swap_term(term.left, term.right, work.read(HUB, leaf)))
    require(work.read(HUB, leaf) == s0, "Inverse swap failed")
    pairs, harness = pair_read(chart, neighbors)
    loop_report, loop_job, stored, loop_stocks = store(chart, keys, row, neighbors)
    require(loop_stocks == stocks, "Reservoir arm changes final material")
    for mode, is_parked in (("full", False), ("reflector_parked", True)):
        static_trace = trial(
            chart, keys, heads, 0, is_parked, stored, loop_stocks, routes
        )
        require(
            static_trace == native_rows["ordinary", mode],
            "Stored same-stock energy alters probe reads",
        )
    loop_report["unchanged_full_and_parked_ray_samples_per_setting"] = (
        STEPS + 1
    ) * len(native_rows["ordinary", "full"][0])
    # Forward the independent JS/Wasm reader only its actual prepared settings.
    optical_edges = sorted({edge(a, b) for k in keys for a, b in sides(chart.faces[k])})
    job = {
        "edges": optical_edges,
        "faces": [chart.faces[k] for k in keys],
        "heads": heads,
        "tour": launch_route,
        "steps": STEPS,
        "second_launch": MARK_INTERVAL,
        "hub": HUB,
        "leaves": leaves,
        "pairs": harness,
        "stored_loop": loop_job,
        "arms": {
            label: {
                "initial": [[*e, str(f.read(*e))] for e in optical_edges],
                "stocks": {n: s[n] for e in optical_edges for n in e},
            }
            for label, f, s in (
                ("ordinary", parked, stocks),
                ("loaded", charged, material),
                ("released", released, stocks),
            )
        },
    }
    independent = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "collider.mjs")], input=json.dumps(job), text=True
        )
    )
    for (arm, mode), expected in native_rows.items():
        require(
            independent["traces"][arm][mode] == [[str(v) for v in r] for r in expected],
            "Python and Collider disagree on the actual optical records",
        )
    require(
        independent["pair_work"] == ["3", "3"]
        and independent["swap_flux"] == ["-1", "3", "-1"],
        "Independent source energy or stroke differs",
    )
    require(
        independent["stored_work"] == loop_report["excess_electric_storage"]
        and independent["stored_release"]
        == loop_report["opened_source_face_first_magnetic"],
        "Collider storage or release reading differs",
    )
    clock_records = {}
    # Each station starts its own comparison at the local tag; distinct posted
    # cadences are repeated in the source-on and source-off preparations.
    timing = APPOINTMENTS[: reply + 1]
    emit = APPOINTMENTS[: MARK_INTERVAL + 1]
    receive = np.cumsum([0, 0.41, 0.47, 0.53, 0.31, 0.55])
    ratios = {}
    for i, arm in enumerate(("ordinary", "loaded")):
        returning = clock_panel(timing, 3 * i)
        outgoing = clock_panel(emit, 3 * i + 1)
        received = clock_panel(receive, 3 * i + 2)
        clock_records[arm] = {
            "return": returning,
            "at_emitter": outgoing,
            "at_receiver": received,
        }
        # A literal four-hand uncertainty interval uses the independently read
        # fast oscillators. Slow oscillators must agree within their own errors.
        e, r = outgoing["elapsed_low_high"][1], received["elapsed_low_high"][1]
        de, dr = (
            outgoing["simultaneous_error_per_hand"][1],
            received["simultaneous_error_per_hand"][1],
        )
        ratios[arm] = [(r - dr) / (e + de), (r + dr) / (e - de)]
    rate_interval = [
        ratios["loaded"][0] / ratios["ordinary"][1],
        ratios["loaded"][1] / ratios["ordinary"][0],
    ]
    require(
        rate_interval[0] <= 1 <= rate_interval[1],
        "A commissioned differential clock shift was resolved",
    )
    # Park both field copies before their final step while allowing the local
    # hand to advance during a resolvable positive wait.
    held_schedule = np.insert(timing, reply, timing[-2] + 0.37)
    held_schedule[-1] += 0.37
    held = clock_panel(held_schedule, 6)

    def fast(hand):
        return hand["elapsed_low_high"][1]

    ordinary_return = clock_records["ordinary"]["return"]
    loaded_return = clock_records["loaded"]["return"]
    return_delta = fast(loaded_return) - fast(ordinary_return)
    delta_error = sum(
        d["simultaneous_error_per_hand"][1] for d in (ordinary_return, loaded_return)
    )
    require(
        abs(return_delta) <= delta_error and fast(held) - fast(loaded_return) > 0.25,
        "Timed echo control failed",
    )
    return {
        "release": RELEASE,
        "run": "level202-r7904",
        "manifest_sha256": MANIFEST,
        "wiring_sha256": wire,
        "verified_reciprocal_extract_sha256": checked,
        "collider_wasm_sha256": independent["wasm_sha256"],
        "source_hub": HUB,
        "source_leaves": leaves,
        "source_charge_thirds": [-3, 1, 1, 1],
        "outward_flux_thirds": [str(charged.read(HUB, b)) for b in leaves],
        "regional_charge": charged.enclosed({HUB, *leaves}),
        "excess_electric_storage_squared_charge_thirds": str(energy),
        "active_swap_field_work": str(swap_work),
        "separated_sources": pairs,
        "same_material_closed_loop": loop_report,
        "freely_released_crossing_control": release_control,
        "native_material_flux_audit": independent["material_audit"],
        "source_receiver": HOME,
        "observed_seams": heads,
        "tagged_read_order": [
            "source seam",
            "middle left seam",
            "middle right seam",
            "far local seam",
            "left face",
            "middle face",
            "right face",
        ],
        "steps": STEPS,
        "exact_tag_response_difference": 0,
        "first_far_response": there,
        "first_reflected_reply_on_launch_seam": reply,
        "full_tag_records_both_preparations": [
            list(map(str, r)) for r in panel["full"]
        ],
        "reflected_seam_reply_both_preparations": [str(r[0]) for r in panel["reply"]],
        "direction_controls_step_one": [list(map(str, left)), list(map(str, right))],
        "direction_determinant": str(det),
        "local_hand_shots_per_setting": SHOTS,
        "emitted_marks_at_local_field_appointments": [0, MARK_INTERVAL],
        "received_marks_at_local_field_appointments": [there, second_at],
        "far_clock_owner": far_seam[0],
        "source_on_off_clock_banks": clock_records,
        "fast_hand_return_difference": return_delta,
        "fast_hand_return_interval": [
            return_delta - delta_error,
            return_delta + delta_error,
        ],
        "clock_rate_double_ratio_interval": rate_interval,
        "joint_confidence_lower_bound_seven_clock_panels": 0.965,
        "held_extra_wait": held,
        "scope": "Fresh load-one preparations on mounted enrollment. Field storage, carrier gateway counts, signed receiver differences and commissioned local hand exposure. A physical mass, bulk proper radii, calibrated null bearings and gravity-dependent proper time require additional identification.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(run(args.archive), default=str, indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "receipt.json").read_text(),
            "Changed source or propagation result",
        )
        print(
            "Verified source energy, all native material branches, two separations, both crossing waves, the tagged return and local clocks."
        )
    else:
        print(out, end="")
