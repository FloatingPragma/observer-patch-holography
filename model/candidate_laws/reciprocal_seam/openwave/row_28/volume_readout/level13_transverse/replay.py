"""Book two ordered Level 13 returns and hold out a second launch.

Tags are fresh overlays on authenticated native snapshot dependencies, not
physical pulses or new entries from the archive. Versions index local books.
"""

import argparse
from collections import defaultdict, deque
from hashlib import sha256
import json
from pathlib import Path

from .....cosmology.level13_observers import causal_windows as causal


HERE = Path(__file__).resolve().parent
STOP = 16
LAUNCHES = (1, 5)
A = 67108864


def require(ok, why):
    if not ok:
        raise ValueError(why)


def shortest(stages, launch, children, gated=False):
    """Earliest completed sequence; ties ordered by named recipient record.

    Each stage stamps a new label, allowing later copies to use that stage
    without losing custody. A stamp at the required owner is immediate.
    With gating, an A-to-B/B-to-A copy travelling through O is discarded.
    """
    source = ((stages[0], launch), 1)
    work, prev = deque([source]), {source: None}
    while work:
        x, role = work.popleft()
        if role == len(stages):
            path = [((x, role), None)]
            while (before := prev[path[-1][0]]) is not None:
                path[-1] = (path[-1][0], before[1])
                path.append((before[0], None))
            path.reverse()
            milestones = [source[0]]
            steps = []
            for ((u, j), _), ((v, k), credit) in zip(path, path[1:]):
                steps.append({
                    "prior_snapshot": list(u), "recipient_snapshot": list(v),
                    "new_origins_credited_to_this_link": credit,
                })
                if k != j:
                    milestones.append(v)
            return {
                "arrival": list(x),
                "duration_ordinals": x[1] - launch,
                "milestones": [list(e) for e in milestones],
                "steps": steps,
            }
        for y, credit in children[x]:
            if gated and role == 2 and y[0] == stages[0]:
                continue
            dest = (y, role + int(y[0] == stages[role]))
            if dest not in prev:
                prev[dest] = ((x, role), credit)
                work.append(dest)
    return {"arrival": None, "duration_ordinals": None, "certified_center_tip": STOP}


def replay(archive):
    center, row, used, archived = causal.archive_receiver(archive, "level13")
    near = causal.enrolled_graph(row)
    require(center == 0 and A in near(center).values(), "Wrong named Level 13 enrollment")
    # Book B before looking at any return. Use the sole remaining gate as
    # the same-replay positive control, with no replacement after seeing B.
    alt = sorted(set(near(center).values()) - {A})
    require(len(alt) == 2, "Missing predeclared alternate central contacts")
    named = dict(zip(("B", "C"), alt, strict=True))

    original = causal.STOP, causal.journal.STOP, causal.journal.chart.CENTRE
    causal.STOP = causal.journal.STOP = STOP
    causal.journal.chart.CENTRE = center
    try:
        depth, graph = causal.cone(center, near)
        loads = {owner: row(owner)[1][0] for owner in depth}
        books, ingress = causal.journal.replay(graph, loads, depth)
        causal.journal.check_native(graph, loads, depth, books, ingress)
    finally:
        causal.STOP, causal.journal.STOP, causal.journal.chart.CENTRE = original

    central = {
        origin: (v, slot, loads[origin]) for (owner, v), credits in ingress.items()
        if owner == center for origin, slot in credits.items()
    }
    require(central == {x: detail for x, detail in archived.items() if detail[0] <= STOP},
            "Independent archived central origin receipts disagree")
    children = defaultdict(list)
    for (owner, v), credits in ingress.items():
        if v == 0 or not credits:
            continue
        dest = (owner, v)
        children[owner, v - 1].append((dest, []))
        for slot in sorted(set(credits.values())):
            peer = (graph[owner][slot], v - 1)
            origins = sorted(o for o, s in credits.items() if s == slot)
            require(all(books[peer][o] == books[dest][o] == loads[o]
                        and o not in books[owner, v - 1] for o in origins),
                    "Booking did not prove an actual new reading from the named supplier")
            children[peer].append((dest, origins))
    for succ in children.values():
        succ.sort()

    # Sensitivity control for the scope of the overlay. Ordinary books and
    # enrollment stay fixed. In this alternative, labels may also traverse
    # a prev-version peer read even when it credits no new ordinary fact.
    consultation = defaultdict(list, {k: x.copy() for k, x in children.items()})
    for (dest, v), credits in ingress.items():
        if not (v and credits):
            continue
        for slot, peer in graph[dest].items():
            if slot not in credits.values():
                e = (peer, v - 1)
                require(e in books, "Uncertified consultation candidate")
                consultation[e].append(((dest, v), []))
    for succ in consultation.values():
        succ.sort()

    def flight(launch, waypoint, gated=False, carrier=children):
        return shortest((center, *waypoint, center), launch, carrier, gated)

    launches = {}
    for i in LAUNCHES:
        rec = {
            name: {
                mode: {sense: flight(i, order, gated)
                       for sense, order in (("forward", (A, peer)), ("reverse", (peer, A)))}
                for mode, gated in (("unrestricted", False), ("transverse_avoids_home", True))
            }
            for name, peer in named.items()
        }
        rec["radial"] = {name: flight(i, (peer,)) for name, peer in {"A": A, **named}.items()}
        launches[str(i)] = rec

    def counts(rec, name, mode="unrestricted"):
        return [rec[name][mode][s]["duration_ordinals"] for s in ("forward", "reverse")]

    first, held = (launches[str(i)] for i in LAUNCHES)
    preliminary = counts(first, "B")
    later = counts(held, "B")
    require(preliminary == [8, 4] and later == [8, 8], "Unexpected two-order comparison")
    require(counts(first, "C") == counts(held, "C") == [4, 4], "Control changed")
    require(counts(first, "C", "transverse_avoids_home") ==
            counts(held, "C", "transverse_avoids_home") == [5, 5],
            "Missing held alternate cross paths")
    b = named["B"]
    alt_service = {
        str(i): [flight(i, order, carrier=consultation)["duration_ordinals"]
                 for order in ((A, b), (b, A), (b,))]
        for i in LAUNCHES
    }
    require(alt_service == {"1": [4, 4, 2], "5": [4, 4, 2]},
            "All-consultation sensitivity control changed")
    b_center_credit = sorted(v for (owner, v), credits in ingress.items()
                             if v and owner == center and b in
                             [graph[owner][slot] for slot in credits.values()])
    require(b_center_credit == [1, 2, 3], "Unexpected eligibility changes for B's service")
    return {
        "instrument": "Commissioned custody labels on credited productive native readings; no physical timing.",
        "release": causal.RELEASE,
        "manifest_sha256": causal.EXPECTED["level13"],
        "material_rows_sha256_sample_only": sha256(b"".join(used[k] for k in sorted(used))).hexdigest(),
        "sampled_material_rows": len(used),
        "native_snapshots_checked": len(books),
        "archived_central_first_receipts_matched": len(central),
        "last_certified_center_version": STOP,
        "owners": {"O": center, "A": A, **named},
        "protocol": "Use fixed A, lowest enrolled alternate B and remaining C. First launch 1, frozen repeat at 5. Same-route early duration is provisional held forecast, with no new fitted delay.",
        "first_pair_and_held_repeat": {
            "early_forward_then_reverse": preliminary,
            "held_forward_then_reverse": later,
            "held_reverse_missed_fixed_repeat_by_ordinals": later[1] - preliminary[1],
        },
        "B_to_center_credited_service_receiver_versions": b_center_credit,
        "all_consultation_counterfactual_forward_reverse_single_B": alt_service,
        "launches": launches,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=causal.ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(replay(args.archive), indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(result == (HERE / "results.json").read_text(), "Changed Level 13 transverse receipt")
        print("Verified Level 13 held transverse returns and archived custody")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
