"""Which regional observers can recover each recorded funding distinction?"""

import argparse
from collections import defaultdict, deque
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
AREA = HERE.parent
sys.path.insert(0, str(AREA))
from check import closure  # noqa: E402
from read import CUT, MASKS, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402


def partition(values):
    classes = defaultdict(list)
    for m in MASKS:
        classes[values[m]].append(m)
    return sorted(classes.values())


def relation_count(nodes, dag):
    past, _ = closure(nodes, dag)
    return sum(bits.bit_count() - 1 for bits in past)


def read_region(parts, frozen):
    records, _, index, paid, received, actions, identified = parts
    keys = tuple(tuple(t) for t in frozen["identifiedTickets"])
    nodes = [index[k] for k in keys]
    a, b = [index[tuple(frozen[n])] for n in ("startTicket", "endTicket")]
    assert set(nodes) == interval(a, b, identified)
    target = sorted(i for t in keys for i in (paid[t], received[t]))
    assert len(set(target)) == 2 * len(keys)
    local = defaultdict(list)
    for i in target:
        h, entry, credit, op, t, payload = records[i]
        local[h].append((entry, credit, op, t, payload))
    local = {h: tuple(w) for h, w in local.items()}
    return {
        "members": keys,
        "records": tuple(sorted(local.items())),
        "ticketOrderCount": relation_count(nodes, identified),
        "actionOrderCount": relation_count(target, actions),
        "local": local,
    }


def certify_home_pairs(rows):
    full = partition({m: rows[m]["records"] for m in MASKS})
    homes = sorted(set().union(*(r["local"] for r in rows.values())))

    def known(subset, include_members):
        return partition(
            {
                m: (
                    rows[m]["members"] if include_members else (),
                    *(rows[m]["local"].get(h, ()) for h in subset),
                )
                for m in MASKS
            }
        )

    changes = {
        str(m): [
            h
            for h in homes
            if rows[m]["local"].get(h, ()) != rows[m + 1]["local"].get(h, ())
        ]
        for m in MASKS
        if m % 2 == 0
    }
    assert changes["10"] == [434] and 434 not in changes["14"]
    # Every sufficient pair must include the sole 10/11 witness and one
    # 14/15 witness, even if funded ticket membership is already known.
    candidates = [(434, h) for h in changes["14"]]
    out = {"equalMemberFirstSwitchDifferences": changes}
    for has_members, name in ((False, "homeBooks"), (True, "membershipAndHomeBooks")):
        assert all(known([h], has_members) != full for h in homes)
        out[name] = [list(p) for p in candidates if known(p, has_members) == full]

    # A cohort identifies a partition iff it separates every pair of masks
    # lying in different classes. Breadth-first union of these distinctions
    # yields a smallest cohort, retaining a named observer for each step.
    def smallest(classes, allowed):
        pairs = [
            (a, b)
            for a, b in combinations(MASKS, 2)
            if not any(a in c and b in c for c in classes)
        ]
        target = (1 << len(pairs)) - 1
        profiles = {}
        for h in allowed:
            detected = sum(
                (1 << i)
                for i, (a, b) in enumerate(pairs)
                if rows[a]["local"].get(h, ()) != rows[b]["local"].get(h, ())
            )
            if detected:
                profiles.setdefault(detected, h)
        frontier, seen = deque([(0, ())]), {0}
        while frontier:
            value, cohort = frontier.popleft()
            if value == target:
                return cohort
            for addition, h in profiles.items():
                expanded = value | addition
                if expanded not in seen:
                    seen.add(expanded)
                    frontier.append((expanded, cohort + (h,)))
        return None

    complete = smallest(full, homes)
    assert complete and known(complete, False) == full
    out["minimumFullCohort"] = complete
    peers = [h for h in homes if h != 434]
    common = known(peers, False)
    first = smallest(common, peers)
    second = smallest(common, [h for h in peers if h not in first])
    assert first and second and set(first).isdisjoint(second)
    assert known(first, False) == common == known(second, False)
    out["finestDisjointCohortClasses"] = common
    out["twoDisjointCohorts"] = [first, second]
    return out


def run():
    frozen = load(AREA.parent / "intervals.json.gz")["arms"]
    groups = {}
    for seed in (1500, 1501):
        parent = CUT if seed == 1500 else CUT / "nested_sources"
        raw = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(h): s for h, s in raw["sites"].items()}
        probes = load(MATERIAL / f"paired-{seed}.json.gz")
        ranks = {7: {}, 8: {}}
        for m in MASKS:
            source = book(raw["modes"]["location"]["runs"][str(m)]["words"])
            # Each source home measures its own net issues during clearance.
            funded = []
            for pair in raw["sourcePairs"]:
                net = [
                    sum(1 if (w & 7) < 3 else -1 for w in source.get(h, b""))
                    for h in pair
                ]
                assert sorted(net) == [0, 1]
                funded.append(net[1])
            assert sum(bit << i for i, bit in enumerate(funded)) == m
            parts = incidence(
                after_source(sites, source), book(probes[str(m)]["11+10"])
            )
            assert parts[-1][2] and parts[-2][2]
            for rank in ranks:
                ranks[rank][m] = read_region(
                    parts, frozen[f"{seed}/{m}"]["intervals"][str(rank)]
                )
        for rank, rows in ranks.items():
            classes = {
                kind: partition({m: r[kind] for m, r in rows.items()})
                for kind in (
                    "records",
                    "members",
                    "ticketOrderCount",
                    "actionOrderCount",
                )
            }
            group = {
                "fundingClasses": classes,
                "countsByMask": {
                    m: [len(r["members"]), r["ticketOrderCount"], r["actionOrderCount"]]
                    for m, r in rows.items()
                },
            }
            if (seed, rank) == (1501, 8):
                assert classes["members"] == [[2, 3], [6, 7], [10, 11], [14, 15]]
                expected = [[2, 3], [6], [7], [10], [11], [14], [15]]
                assert classes["records"] == classes["ticketOrderCount"] == expected
                assert classes["actionOrderCount"] == expected
                group["smallestObservers"] = certify_home_pairs(rows)
                # Each class's probability is (even + odd + t(even - odd))/8.
                group["evenOddCountsByJournalClass"] = [
                    [
                        sum((m & 13).bit_count() % 2 == side for m in cls)
                        for side in (0, 1)
                    ]
                    for cls in expected
                ]
                group["relationChangeOddToEven"] = [
                    {
                        "masks": [odd, even],
                        "ticketOrderChange": rows[even]["ticketOrderCount"]
                        - rows[odd]["ticketOrderCount"],
                        "actionOrderChange": rows[even]["actionOrderCount"]
                        - rows[odd]["actionOrderCount"],
                    }
                    for odd, even in ((3, 2), (6, 7), (10, 11), (15, 14))
                ]
            groups[f"{seed}/{rank}"] = group
    return groups


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    target = HERE / "classes.json"
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.record:
        target.write_text(data)
    else:
        assert target.read_text() == data
