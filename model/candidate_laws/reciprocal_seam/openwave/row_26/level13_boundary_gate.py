"""Test whether a small reversible change of seam enrollment acts as a volume and work control."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...observer_tests.geometry.matched_material_disk import read_shard, verify_file
from ...thermal_probes.material.level13_source import replay, retained_hand
from ...thermal_probes.work.work_probe import INITIAL_WEIGHT, MAX_WEIGHT, observed
from ..row_02.herald import require
from ..row_30.cross_level import enrolled_graph

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
RESULT = HERE / "level13-boundary-gate.json"
MATERIAL = RUNS.parent / "thermal_probes/material/level13-source.json"


def distances(neighbors, center, radius, gate=None):
    reached = {center: 0}
    queue = deque([center])
    while queue:
        owner = queue.popleft()
        depth = reached[owner]
        if depth == radius:
            continue
        for peer in neighbors(owner).values():
            if peer in reached or (gate and {owner, peer} == set(gate)):
                continue
            reached[peer] = depth + 1
            queue.append(peer)
    return reached


def source_window(neighbors, histories, center, sources):
    # Work from geometry first. A control wire must be beyond all source sites,
    # decisive for at least one arrival, and have a held single as one input.
    # That last eligibility condition makes the support stroke fully reversible
    # in both registered sharp energy rules independently of the other site's stock.
    search = distances(neighbors, center, 12)
    require(set(sources).issubset(search), "Source is outside bounded survey")
    first = max(search[i] for i in sources) + 2
    for radius in range(first, 13):
        full = {k: v for k, v in search.items() if v <= radius}
        census = []
        for left in sorted(k for k, v in full.items() if v == radius - 1):
            for right in sorted(neighbors(left).values()):
                if full.get(right) != radius:
                    continue
                short = distances(neighbors, center, radius, (left, right))
                lost = sorted(full.keys() - short.keys())
                held = min(
                    (k for k in (left, right) if histories(k)[0] == 1), default=None
                )
                census.append((lost, held, (left, right)))
        valid = [
            (len(lost), wire, held, lost)
            for lost, held, wire in census
            if lost and held is not None
        ]
        if valid:
            _, gate, held, lost = min(valid)
            return (
                radius,
                full,
                gate,
                held,
                lost,
                {
                    "enrolled_outer_wires_screened": len(census),
                    "wires_changing_receipts": sum(bool(r[0]) for r in census),
                    "reversible_controls_changing_receipts": len(valid),
                },
            )
    raise ValueError(
        "No eligible nearby reversible enrollment change in this source window"
    )


def snapshot_control(
    reader, adjacent, full, settings, center, radius, arms, sources, folder
):
    """Replay actual v3 scheduling. A path to center by r cannot leave its r-ball."""
    owners = sorted(full)
    indices = {v: i for i, v in enumerate(owners)}
    program = folder / "scheduled"
    subprocess.run(
        ["c++", "-std=c++17", "-O2", RUNS / "scheduled.cpp", "-o", program], check=True
    )
    layouts = {}
    for name, omitted in settings.items():
        peers = np.full((len(owners), 3), -1, dtype="<i4")
        for owner in owners:
            for slot, peer in adjacent(owner).items():
                if peer in indices and not (omitted and {owner, peer} == set(omitted)):
                    peers[indices[owner], slot] = indices[peer]
        peers.tofile(folder / "peers")
        wanted = distances(adjacent, center, radius, omitted)
        words = []
        support = set(wanted)
        rim = sorted(k for k, v in wanted.items() if v == radius)
        boundaries = [
            [a, b]
            for a in sorted(support)
            for b in adjacent(a).values()
            if b not in support and not (omitted and {a, b} == set(omitted))
        ]
        signatures = set()
        for label, prepared in arms.items():
            loads = np.array([reader(k)[1][0] for k in owners], dtype="u1")
            for owner, load in zip(sources, prepared, strict=True):
                loads[indices[owner]] = load
            loads.tofile(folder / "loads")
            subprocess.run(
                [
                    program,
                    str(len(owners)),
                    folder / "peers",
                    folder / "loads",
                    folder / "journal",
                ],
                check=True,
                capture_output=True,
            )
            block = np.fromfile(folder / "journal", dtype="<u2").reshape(
                len(owners), len(owners)
            )[indices[center]]
            mask = (block >> 4) <= radius
            arrived = [k for k, t in zip(owners, mask, strict=True) if t]
            require(
                set(arrived) == support,
                "Scheduled receipts differ from predicted neighbors",
            )
            require(
                all(
                    int(block[indices[k]]) >> 4 == wanted[k]
                    and (int(block[indices[k]]) >> 2) & 3 == loads[indices[k]]
                    for k in arrived
                ),
                "Incorrect receipt depth or transported reading",
            )
            require(
                set(sources) <= support, "A gate removed the source from the survey"
            )
            signatures.add(tuple(map(int, block[mask] & 0xFFF3)))
            words.append(
                {
                    "arm": label,
                    "corroborated_source_readings": [
                        int((block[indices[k]] >> 2) & 3) for k in sources
                    ],
                }
            )
        require(len(signatures) == 1, "Unmarked timings changed across source words")
        layouts[name] = {
            "reporting_origins": len(support),
            "outermost_origins": len(rim),
            "witnessed_links_crossing_cut": len(boundaries),
            "source_readings": words,
        }
    return layouts


def material_balance(read, history, adjacent, interior, overrides, omitted):
    result = replay(read, overrides, withheld=[omitted] if omitted else [])
    changed = {tuple(c["sites"]): c["arm"] for c in result["changed_contacts"]}

    def prepared(k):
        return int(overrides.get(k, read(k)[1][0]))

    def final(k):
        return result["terminal_changes"].get(k, [None, int(read(k)[1][1])])[1]

    counts = {"internal_strict": 0, "incoming_units": 0, "outgoing_units": 0}
    related = sorted(
        {tuple(sorted((a, b))) for a in interior for b in adjacent(a).values()}
    )
    starting_bonds = 0
    for a, b in related:
        if omitted and {a, b} == set(omitted):
            continue
        require(
            {final(a), final(b)} != {0, 2},
            "Unsettled complementary material on an enrolled bond",
        )
        starting_bonds += int({prepared(a), prepared(b)} == {0, 2})
        if (a, b) in changed:
            x, y, status = changed[a, b]
        else:
            _, _, x, y, status = next(e for e in history(a)[2] if e[1] == b)
        if status != 1:
            continue
        if a in interior and b in interior:
            counts["internal_strict"] += 1
        else:
            donor = a if x == 2 else b
            counts["outgoing_units" if donor in interior else "incoming_units"] += 1
    initial = sum(map(prepared, interior))
    terminal = sum(map(final, interior))
    require(
        terminal - initial == counts["incoming_units"] - counts["outgoing_units"],
        "Boundary stock imbalance",
    )
    energy = sum((prepared(k) - 1) ** 2 - (final(k) - 1) ** 2 for k in interior)
    require(
        energy
        == 2 * counts["internal_strict"]
        + counts["incoming_units"]
        + counts["outgoing_units"],
        "Sharp site energy and crossing services differ",
    )
    panel = {
        **counts,
        "region_prepared_units": initial,
        "region_released_units": terminal,
        "ordinary_site_energy_drop_gaps": energy / 2,
        "initial_incident_bond_energy_after_setting_gaps": starting_bonds / 2,
        "released_incident_bond_energy_gaps": 0,
    }
    if omitted:
        starting = [prepared(k) for k in omitted]
        settled = [final(k) for k in omitted]
        opening = int(set(settled) == {0, 2})
        panel["support_cycle"] = {
            "before_first_withdrawal": starting,
            "withheld_settled_loads": settled,
            "initial_withdrawal_bond_work_on_material_gaps": -int(
                set(starting) == {0, 2}
            )
            / 2,
            "reopen_after_settling_bond_work_on_material_gaps": opening / 2,
            "strict_service_on_reopening": bool(opening),
            "loads_after_reopened_service": [1, 1] if opening else settled,
            "subsequent_withdrawal_bond_work_on_material_gaps": 0,
            "postsettlement_reopen_then_withdraw_restores_stocks": not opening,
        }
    return panel


def stroke(a, b, consent, weight):
    """Switch a consent register, routing its bond energy change into a finite weight."""
    energy = int({a, b} == {0, 2})
    change = (2 * consent - 1) * energy
    if 0 <= weight + change <= MAX_WEIGHT:
        return 1 - consent, weight + change
    return consent, weight


def support_meter():
    checked = 0
    for a, b, consent, weight in product(
        range(3), range(3), range(2), range(MAX_WEIGHT + 1)
    ):
        after, pointer = stroke(a, b, consent, weight)
        energy = int({a, b} == {0, 2})
        require(
            consent * energy + weight == after * energy + pointer
            and stroke(a, b, after, pointer) == (consent, weight),
            "Support stroke is not reversible",
        )
        checked += 1
    contrasts = {}
    for label, q in (("held_single", (1, 2)), ("supplied_opposite_loads", (0, 2))):
        _, on = stroke(*q, 0, INITIAL_WEIGHT)
        _, off = stroke(*q, 1, INITIAL_WEIGHT)
        contrasts[label] = {
            "close_enrollment_work_on_material_gaps": (INITIAL_WEIGHT - off) / 2,
            "open_enrollment_work_on_material_gaps": (INITIAL_WEIGHT - on) / 2,
        }
    return {
        "checked_consent_load_weight_inputs": checked,
        "stroke_calibrations": contrasts,
        "units": "One half gap for one enrolled complementary bond; the on-site assignment is independent of consent. A supplied complementary control is read on a held input before allowing ordinary material repair.",
    }


def joined_marker_work(read, history, adjacent, center, sources, arms, search, control):
    fitted = search[control]
    require(
        search["source_reader"] == center
        and search["source_sites"] == sources
        and {tuple(v) for v in arms.values()}
        == {tuple(row["loads"]) for row in fitted["source_observations"]},
        "Different optical and work sources",
    )
    wire = tuple(fitted["gate"])
    region = set(distances(adjacent, center, search["source_complete_radius"]))
    require(
        set(sources) <= region and set(wire) & region,
        "Actuator lies outside the source accounting region",
    )
    first, second = (fitted[k] for k in ("enrolled", "withheld"))
    require(
        first["stations"] == second["stations"] == fitted["marker_stations"]
        and first == fitted["restored"]
        and second["optical_volume"] != first["optical_volume"],
        "No restored same-marker optical deformation",
    )
    accounts = {}
    for word, loads in sorted(arms.items()):
        initial = dict(zip(sources, loads))
        on = material_balance(read, history, adjacent, region, initial, None)
        off = material_balance(read, history, adjacent, region, initial, wire)
        enrolled_arm = replay(read, initial)
        withheld_arm = replay(read, initial, withheld=[wire])
        on_final = enrolled_arm["terminal_changes"]
        off_final = withheld_arm["terminal_changes"]
        on_loads = [on_final.get(k, [None, int(read(k)[1][1])])[1] for k in wire]
        restored = (
            on_final == off_final
            and off["support_cycle"][
                "postsettlement_reopen_then_withdraw_restores_stocks"
            ]
        )
        consent_out, weight_out = stroke(*on_loads, 1, INITIAL_WEIGHT)
        consent_back, weight_back = stroke(
            *off["support_cycle"]["withheld_settled_loads"], consent_out, weight_out
        )
        require(
            (consent_out, consent_back) == (0, 1),
            "Finite work weight prevented an actuator stroke",
        )
        withdraw = (INITIAL_WEIGHT - weight_out) / 2
        reopen = (weight_out - weight_back) / 2
        require(
            reopen
            == off["support_cycle"]["reopen_after_settling_bond_work_on_material_gaps"],
            "Settled bond and independently switched support weight disagree",
        )
        accounts[word] = {
            "enrolled_account": on,
            "withheld_account": off,
            "originally_booked_marker_hand_readings": {
                str(owner): {
                    "enrolled": retained_hand(read, enrolled_arm, owner),
                    "withheld": retained_hand(read, withheld_arm, owner, [wire]),
                }
                for owner in fitted["archived_marker_hands"]
            },
            "released_stocks_match_and_restore": restored,
            "weight_pointer_before_withdrawn_restored": [
                INITIAL_WEIGHT,
                weight_out,
                weight_back,
            ],
            "work_on_settled_material_withdrawing_and_restoring_consent_gaps": [
                withdraw,
                reopen,
            ],
            "net_two_switch_work_gaps": withdraw + reopen,
            "signed_bond_work_per_fitted_optical_volume": (reopen - withdraw)
            / (2 * (second["optical_volume"] - first["optical_volume"]))
            if restored
            else None,
        }
    return {
        "gate": wire,
        "markers": first["stations"],
        "accounting_sites": sorted(region),
        "enrolled_optical_volume_area": [
            first["optical_volume"],
            first["optical_area"],
        ],
        "withheld_optical_volume_area": [
            second["optical_volume"],
            second["optical_area"],
        ],
        "surviving_marker_hands": fitted["archived_marker_hands"],
        "four_source_work_and_boundary_accounts": accounts,
        "scope": "Endpoint work is in the registered bond-support instrument. Optical fits use squared and cubed half-return versions. No physically timed quasistatic ramp, proper-volume constitutive law or matched proper-area response is supplied.",
    }


def optical_gate_work_census(read, history, adjacent, center, sources, arms, search):
    """Measure the same settled boundary support on each optically assayed gate."""
    region = set(distances(adjacent, center, search["source_complete_radius"]))
    census = []
    for trial in search["gate_trials"]:
        wire = tuple(trial["gate"])
        per_word = {}
        for word in ("00", "01", "10", "11"):
            initial = dict(zip(sources, arms[word], strict=True))
            panel = material_balance(read, history, adjacent, region, initial, wire)
            cycle = panel["support_cycle"]
            _, weight = stroke(*cycle["withheld_settled_loads"], 0, INITIAL_WEIGHT)
            per_word[word] = {
                "reopening_work_on_settled_material_gaps": (INITIAL_WEIGHT - weight)
                / 2,
                "strict_service_on_reopening": cycle["strict_service_on_reopening"],
                "regional_site_energy_drop_gaps": panel[
                    "ordinary_site_energy_drop_gaps"
                ],
            }
        reopen = [
            p["reopening_work_on_settled_material_gaps"] for p in per_word.values()
        ]
        census.append(
            {
                "gate": wire,
                "changed_fit_volumes": trial["changed_fit_volumes"],
                "source_words": per_word,
                "connected_reopening_work_gaps": (
                    reopen[0] - reopen[1] - reopen[2] + reopen[3]
                )
                / 8,
            }
        )
    return census


def run(cache, center, sources, arms, folder, optical_search):
    search = json.loads(optical_search.read_text())
    source_path = MATERIAL
    original = json.loads(source_path.read_text())
    require(
        (original["center"], original["source_sites"], original["arm_inputs"])
        == (center, sources, arms),
        "The stress and boundary experiments have different source bookings",
    )
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    manifest = cache / "manifest.json"
    verify_file(manifest, identity["archived_manifest_sha256"])
    entry = json.loads(manifest.read_text())["shards"][0]
    path = cache / Path(entry["path"]).name
    graph, rows = read_shard(path, entry)
    require(
        identity["passed"] and identity["owners_compared_exhaustively"] == 20 * 4**13,
        "L13 archive lacks v3 provenance",
    )

    def read(k):
        require(0 <= k < len(rows), "Unrecorded exterior required")
        return tuple(map(int, graph[k])), rows[k]

    adjacent = enrolled_graph(read)
    history = observed(read)
    radius, full, gate, held, lost, census = source_window(
        adjacent, history, center, sources
    )
    require(
        len(set(sources)) == 4 and held not in sources and len(arms) == 4,
        "Held support or source does not match the experiment",
    )
    gates = {"enrolled": None, "withheld": gate}
    active = []
    candidates = []
    for a in sorted(k for k, v in full.items() if v == radius - 1):
        for b in sorted(adjacent(a).values()):
            if full.get(b) != radius:
                continue
            candidates.append((a, b))
            if not any(e[1] == b and e[4] for e in history(a)[2]):
                continue
            other = distances(adjacent, center, radius, (a, b))
            if len(full) - len(other) == len(lost):
                active.append((a, b))
    if active:
        gates["active_withheld"] = min(active)
    layouts = snapshot_control(
        read, adjacent, full, gates, center, radius, arms, sources, folder
    )
    inner = {k for k, v in full.items() if v < radius}
    ledger = {
        name: {
            word: material_balance(
                read, history, adjacent, inner, dict(zip(sources, inputs)), wire
            )
            for word, inputs in arms.items()
        }
        for name, wire in gates.items()
    }
    # Survey all boundary withdrawals, including controls with no change in the
    # version-limited observer coverage. Do not select by pressure contrast.
    census_strokes = []
    word_order = ("00", "01", "10", "11")
    for wire in candidates:
        panel = [
            material_balance(
                read, history, adjacent, inner, dict(zip(sources, arms[w])), wire
            )
            for w in word_order
        ]
        reopen = [
            p["support_cycle"]["reopen_after_settling_bond_work_on_material_gaps"]
            for p in panel
        ]

        def contrast(values):
            a, b, c, d = values
            return (a - b - c + d) / 8

        census_strokes.append(
            {
                "gate": wire,
                "origins_by_cut": len(distances(adjacent, center, radius, wire)),
                "bond_reopening_work_by_word_gaps": reopen,
                "connected_reopening_work_gaps": contrast(reopen),
                "connected_regional_site_drop_gaps": contrast(
                    [p["ordinary_site_energy_drop_gaps"] for p in panel]
                ),
            }
        )
    later_cap = radius + 8
    later = distances(adjacent, center, later_cap, gate)
    followups = [
        {
            "origin": k,
            "enrolled_first_version": full[k],
            "withheld_first_version_by_cap": later.get(k),
        }
        for k in lost
    ]
    contacts = [e for e in history(gate[0])[2] if e[1] == gate[1]]
    require(
        len(contacts) == 1 and contacts[0][4] == 0 and history(held)[:2] == (1, 1),
        "Held stock does not witness the enrolled quiet control",
    )
    return {
        "law": "Reciprocal Seam v3",
        "level": 13,
        "material_seed": identity["seed"],
        "shard_sha256": entry["sha256"],
        "shard_bytes": entry["bytes"],
        "center": center,
        "source_sites": sources,
        "four_source_receipt_sha256": sha256(source_path.read_bytes()).hexdigest(),
        "arm_inputs": arms,
        "radius_in_local_versions": radius,
        "changed_gate": list(gate),
        "held_single": held,
        "original_quiet_contact": contacts[0],
        "lost_origin_ids_at_fixed_version": lost,
        "eligibility_census": census,
        "surveys": layouts,
        "delayed_report_search_through_version": later_cap,
        "delayed_report_results": followups,
        "active_wires_with_same_receipt_count_change": active,
        "same_count_active_gate": gates.get("active_withheld"),
        "fixed_accounting_interior": sorted(inner),
        "source_and_boundary_accounts": ledger,
        "all_boundary_withdrawals": census_strokes,
        "same_marker_survey_sha256": sha256(optical_search.read_bytes()).hexdigest(),
        "optical_actuator_work": {
            k: joined_marker_work(
                read, history, adjacent, center, sources, arms, search, k
            )
            for k in ("positive_control", "fine_control")
        },
        "optical_gate_work_census": optical_gate_work_census(
            read, history, adjacent, center, sources, arms, search
        ),
        "separate_support_meter": support_meter(),
        "support_stroke_in_ordinary_site_and_bond_work_gaps": {
            "withhold": 0,
            "restore": 0,
            "scope": "Site energy is independent of consent. The switched bond energy is one half gap only for complementary 0/2 loads. One endpoint is a held single on every arm before, during and after settlement. The switched term and every material transfer attributable to this quiet gate vanish. These are calculated assignments on a reversible support instrument.",
        },
        "measured_proper_volumes": None,
        "measured_matched_proper_areas": None,
        "equilibrium_pressure_difference": None,
        "domain": "Original mutually enrolled graph and a staged withdrawal of one consent. The unchanged journal rule was run anew for each source and gate setting. The scheduled finite patch is exact for the central prefixes reported. Stocks on surviving offers obey the same sharp comparisons, since a held single cannot execute a strict transfer. Other service ranks and terminal appointments are outside this equality. Counts and boundary links are independently readable; conversion to proper volume and area is unestablished.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument(
        "--source",
        type=Path,
        help="JSON containing center, source_sites and arm_inputs",
    )
    cli.add_argument(
        "--optical-search", type=Path, default=HERE / "level13-optical-actuator.json"
    )
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    spec = json.loads((args.source or MATERIAL).read_text())
    with TemporaryDirectory() as folder:
        result = run(
            args.cache,
            spec["center"],
            spec["source_sites"],
            spec["arm_inputs"],
            Path(folder),
            args.optical_search,
        )
    if args.verify:
        require(
            json.dumps(result, sort_keys=True)
            == json.dumps(json.loads(RESULT.read_text()), sort_keys=True),
            "Boundary control differs from the receipt",
        )
        print(
            "Verified four Level 13 source words, 25 optical gate-work comparisons and both restored marker fits."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
