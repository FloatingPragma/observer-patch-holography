"""Exact local replay of sharp seam contacts under simultaneous source preparations."""

import argparse
from functools import cache
from hashlib import sha256
import heapq
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ...openwave.row_30.cross_level import level13_rows, require
from .switch import repair


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
RESULT = HERE / "level13-source.json"


def replay(reader, initial, withheld=()):
    """Follow all changed sharp inputs to their final records in native opportunity order.

    A withheld seam receives one refused opportunity. Sealed ballots determine
    the relative order of all other opportunities. A removed service can change
    their numerical dependency ranks; only their sharp comparisons are returned.
    """
    gates = {tuple(sorted(map(int, pair))) for pair in withheld}
    initial = {int(o): int(q) for o, q in initial.items()}
    require(all(q in (0, 1, 2) for q in initial.values()), "Illegal source load")
    fetched = {}

    @cache
    def read(owner):
        peers, row = reader(owner)
        require(row[47] == 1 and len(set(peers)) == 3, "Uncertified native site")
        fetched[owner] = bytes(row)
        return tuple(map(int, peers)), row

    @cache
    def contact(edge):
        a, b = edge
        aa, ra = read(a)
        bb, rb = read(b)
        require(a in bb and b in aa, "Missing reciprocal wire")
        i, j = aa.index(b), bb.index(a)
        x, y = int(ra[4 + i]), int(rb[4 + j])
        q, p, k = x & 3, (x >> 2) & 3, x >> 4
        require(
            y == 16 * k + 4 * q + p and q <= 2 and p <= 2, "Unmatched reciprocal stock"
        )
        booked = bool(int(ra[7]) & (1 << i) and int(rb[7]) & (1 << j))
        order = int.from_bytes(ra[8 + 2 * i : 10 + 2 * i].tobytes(), "little")
        require(
            order == int.from_bytes(rb[8 + 2 * j : 10 + 2 * j].tobytes(), "little")
            and (order > 0) == booked
            and k == (int({q, p} == {0, 2}) if booked else 3),
            "Enrollment, rank or decision failed",
        )
        ba, bb = (int.from_bytes(row[14:22].tobytes(), "little") for row in (ra, rb))
        require(ba != bb, "Tied native ballots")
        return (-max(ba, bb), -min(ba, bb)), (q, p), k, order

    @cache
    def opportunities(owner):
        peers, row = read(owner)
        edges = [tuple(sorted((owner, peer))) for peer in peers]
        edges.sort(key=lambda edge: contact(edge)[0])
        current = int(row[0])
        for edge in edges:
            _, inputs, k, _ = contact(edge)
            i = edge.index(owner)
            require(inputs[i] == current, "Archived pre-contact load is discontinuous")
            if k == 1:
                current = 1
        require(current == row[1], "Contacts fail to reconstruct the sealed load")
        return edges

    pending = []
    queued = set()

    def enqueue(edge):
        if edge not in queued:
            heapq.heappush(pending, (contact(edge)[0], edge))
            queued.add(edge)

    delta = {}
    for owner, new in initial.items():
        difference = new - int(read(owner)[1][0])
        if difference:
            delta[owner] = difference
        for edge in opportunities(owner):
            enqueue(edge)
    for edge in gates:
        require(
            contact(edge)[2] != 3, "The proposed withheld link was already declined"
        )
        enqueue(edge)

    changed = []
    while pending:
        key, edge = heapq.heappop(pending)
        _, pre, status, depth = contact(edge)
        after = (1, 1) if status == 1 else pre
        new = tuple(q + delta.get(site, 0) for site, q in zip(edge, pre))
        require(
            all(q in (0, 1, 2) for q in new), "A causal input escaped the stock code"
        )
        decision = 3 if status == 3 or edge in gates else int(set(new) == {0, 2})
        outgoing = repair(*new) if decision != 3 else new
        if pre != new or decision != status:
            changed.append(
                {
                    "sites": list(edge),
                    "archived_rank": depth,
                    "baseline": [*pre, status],
                    "arm": [*new, decision],
                }
            )
        for site, old, actual in zip(edge, after, outgoing):
            if actual == old:
                delta.pop(site, None)
            else:
                delta[site] = actual - old
                for future in opportunities(site):
                    if contact(future)[0] > key:
                        enqueue(future)
    terminal = {}
    for site, difference in sorted(delta.items()):
        old = int(read(site)[1][1])
        terminal[site] = [old, old + difference]
    require(
        sum(v[1] - v[0] for v in terminal.values())
        == sum(q - int(read(o)[1][0]) for o, q in initial.items()),
        "Sharp inventory failed to balance",
    )
    h = sha256()
    for owner, data in sorted(fetched.items()):
        h.update(owner.to_bytes(4, "little") + data)
    return {
        "terminal_changes": terminal,
        "changed_contacts": changed,
        "processed_opportunities": len(queued),
        "certified_owners_read": len(fetched),
        "read_rows_sha256": h.hexdigest(),
    }


def retained_hand(reader, arm, owner, withheld=()):
    """Check if an originally booked sender keeps its two exposures and quadrature.

    All chart and trial inputs are fixed for an originally booked source. A
    change of terminal stock or sibling reservation can remove its booking.
    """
    peers, row = reader(owner)
    if row[22] != 1:
        return {"historically_booked": False, "retained": None}
    gates = {tuple(sorted(pair)) for pair in withheld}

    def sibling(site):
        return (site & ~3) + (0 if site % 4 == 3 else 3)

    def enrolled(site, other):
        left, lrow = reader(site)
        right, rrow = reader(other)
        return (
            other in left
            and site in right
            and tuple(sorted((site, other))) not in gates
            and bool(int(lrow[7]) & (1 << list(left).index(other)))
            and bool(int(rrow[7]) & (1 << list(right).index(site)))
        )

    def released(site):
        links, srow = reader(site)
        final = arm["terminal_changes"].get(
            site, arm["terminal_changes"].get(str(site), [None, int(srow[1])])
        )[1]
        partner = int(links[int(srow[3])]) if srow[2] == 2 else None
        for e in arm["changed_contacts"]:
            if site not in e["sites"] or e["baseline"][2] == e["arm"][2]:
                continue
            a, b = e["sites"]
            other = b if site == a else a
            if e["baseline"][2] == 1 and partner == other:
                partner = None
            if e["arm"][2] == 1:
                partner = other
        return final, partner

    b = int(peers[int(row[23])])
    require(b == sibling(owner), "Hand missing its sibling receiver")
    center = owner if owner % 4 == 3 else b
    family = [center, *reader(center)[0]]
    proposals = [int(s) for s in family if enrolled(int(s), sibling(int(s)))]
    winner = max(
        proposals,
        default=None,
        key=lambda s: int.from_bytes(reader(s)[1][14:22].tobytes(), "little"),
    )
    q, partner = released(owner)
    _, other_partner = released(b)
    kept = (
        q == 1
        and (partner is None or owner < partner)
        and enrolled(owner, b)
        and winner == owner
        and (other_partner is None or b == partner)
    )
    return {
        "historically_booked": True,
        "retained": kept,
        "exposures": [
            int.from_bytes(row[i : i + 2].tobytes(), "little") for i in (40, 42)
        ]
        if kept
        else None,
        "quadrature_word": int(row[33]) if kept else None,
    }


def small_check():
    archive = RUNS / "level1-seed2026120113.npz"
    with np.load(archive, allow_pickle=False) as src:
        graph = src["neighbors"]
        primary = src["primary_rows"]
    p = HERE.parents[1] / "openwave/row_26/boundary-survey-records.npz"
    with np.load(p, allow_pickle=False) as src:
        native = src["rows"]

    def reader(site):
        return graph[site], primary[site]

    checked, hands = [], []
    for arm in native:
        changes = {
            s: int(arm[s, 0]) for s in np.flatnonzero(arm[:, 0] != primary[:, 0])
        }
        run = replay(reader, changes)
        restored = primary[:, 1].copy()
        for site, (_, new) in run["terminal_changes"].items():
            restored[site] = new
        require(
            np.array_equal(restored, arm[:, 1]),
            "Full native sphere and local replay differ",
        )
        words = primary[:, 4:7].copy()
        for event in run["changed_contacts"]:
            a, b = event["sites"]
            q, p, k = event["arm"]
            words[a, list(graph[a]).index(b)] = q + 4 * p + 16 * k
            words[b, list(graph[b]).index(a)] = p + 4 * q + 16 * k
        require(np.array_equal(words, arm[:, 4:7]), "A native contact was missed")
        booked = np.flatnonzero(primary[:, 22] == 1)
        for owner in booked:
            readout = retained_hand(reader, run, int(owner))
            require(
                readout["retained"] == (arm[owner, 22] == 1),
                "Native hand eligibility differs",
            )
            if readout["retained"]:
                require(
                    readout["quadrature_word"] == arm[owner, 33]
                    and readout["exposures"]
                    == [
                        int.from_bytes(arm[owner, i : i + 2].tobytes(), "little")
                        for i in (40, 42)
                    ],
                    "Native hand readout failed",
                )
        hands.append(len(booked))
        checked.append(len(changes))
    return {
        "arms_checked": len(checked),
        "owners_per_arm": len(graph),
        "contact_endpoint_words_per_arm": int(words.size),
        "changed_preparations": checked,
        "historically_booked_hand_checks": sum(hands),
    }


def verify_full_gate(table):
    """Independently close an active wire in the production 320-site C++ replay."""
    from ...openwave.row_04.named_observer import LEFT, RIGHT, replay as native_gate

    with np.load(RUNS / "level2-seed2026120113.npz", allow_pickle=False) as saved:
        graph, reverse, mouths, archived = [
            saved[k] for k in ("neighbors", "reverse", "mouths", "primary_rows")
        ]
        seed = int(saved["seed"])
    slot = list(graph[LEFT]).index(RIGHT)
    with TemporaryDirectory() as folder:
        original, native = native_gate(
            Path(folder), table, seed, graph, reverse, mouths, slot
        )
    require(
        np.array_equal(archived, original),
        "Production control differs from archived baseline",
    )

    def reader(site):
        return graph[site], archived[site]

    arm = replay(reader, {}, [(LEFT, RIGHT)])
    terminal = archived[:, 1].copy()
    words = archived[:, 4:7].copy()
    for site, (_, new) in arm["terminal_changes"].items():
        terminal[site] = new
    for e in arm["changed_contacts"]:
        a, b = e["sites"]
        q, p, k = e["arm"]
        words[a, list(graph[a]).index(b)] = q + 4 * p + 16 * k
        words[b, list(graph[b]).index(a)] = p + 4 * q + 16 * k
    require(
        np.array_equal(terminal, native[:, 1])
        and np.array_equal(words, native[:, 4:7]),
        "Local held-wire control differs from the full native C++ experiment",
    )
    booked = np.flatnonzero(archived[:, 22] == 1)
    for site in booked:
        hand = retained_hand(reader, arm, int(site), [(LEFT, RIGHT)])
        require(hand["retained"] == (native[site, 22] == 1), "Withheld grant disagrees")
        if hand["retained"]:
            require(
                hand["quadrature_word"] == native[site, 33]
                and hand["exposures"]
                == [
                    int.from_bytes(native[site, i : i + 2].tobytes(), "little")
                    for i in (40, 42)
                ],
                "Withheld hand disagrees",
            )
    return len(native), len(booked)


def run(folder, spec):
    reader, used = level13_rows(
        folder, folder / "manifest.json", RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    )
    sites, arms = spec["source_sites"], spec["arm_inputs"]
    meter = spec.get("meter_sites", [])
    baseline = {s: int(reader(s)[1][0]) for s in sites}
    four = {}
    hands = {}
    selected_hands = spec.get("survey_hands", [])
    gates = spec.get("gate_controls", {})
    for word, loads in arms.items():
        result = replay(reader, dict(zip(sites, loads, strict=True)))
        result["meter_terminal"] = [
            result["terminal_changes"].get(s, [None, int(reader(s)[1][1])])[1]
            for s in meter
        ]
        result["terminal_changes"] = {
            str(k): v for k, v in result["terminal_changes"].items()
        }
        four[word] = result
        hands[word] = {}
        for name, gates_held in {"unchanged": [], **gates}.items():
            gated = (
                replay(reader, dict(zip(sites, loads, strict=True)), gates_held)
                if gates_held
                else result
            )
            hands[word][name] = {
                str(k): retained_hand(reader, gated, k, gates_held)
                for k in selected_hands
            }
    unmodified = replay(reader, baseline)
    require(
        not unmodified["changed_contacts"] and not unmodified["terminal_changes"],
        "Unchanged source fails",
    )
    return {
        "law": "Reciprocal Seam v3",
        "level": 13,
        "seed": 2026120113,
        "center": spec["center"],
        "source_sites": sites,
        "arm_inputs": arms,
        "meter_sites": meter,
        "survey_hands": selected_hands,
        "gate_controls": gates,
        "survey_hand_readouts": hands,
        "baseline_input": [baseline[s] for s in sites],
        "identity_manifest_sha256": sha256(
            (folder / "manifest.json").read_bytes()
        ).hexdigest(),
        "used_shards_sha256": used,
        "small_sphere_complete_validation": small_check(),
        "arms": four,
        "scope": "Exact terminal sharp material and changed reciprocal contact words. Only owners with a differing input transmit a difference. Other full-sphere contacts remain as deposited. Unchanged enrollment preserves journal supplier paths and origin-arrival versions. The study does not construct detector bookings, mechanical energy, proper volumes or pressures.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("--source", type=Path)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument(
        "--native-gate-table",
        type=Path,
        help="Also exercise a full C++ held-wire run with a verified production table.",
    )
    args = cli.parse_args()
    spec = json.loads((args.source or RESULT).read_text())
    measured = run(args.cache, spec)
    if args.verify:
        require(
            measured == json.loads(RESULT.read_text()), "Replayed Level 13 arms differ"
        )
        print(
            "Verified sharp contacts, terminal loads and all four reference-sphere controls."
        )
        if args.native_gate_table:
            owners, hands = verify_full_gate(args.native_gate_table)
            print(
                f"Verified the held-wire C++ control on {owners} owners and {hands} originally booked hands."
            )
    else:
        print(json.dumps(measured, indent=2))
