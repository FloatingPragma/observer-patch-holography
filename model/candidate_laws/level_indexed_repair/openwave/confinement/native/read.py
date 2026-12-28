"""Compare source shutters on bilateral books at three distinct catcher settings."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "experiments/particle_identification/three_deposits"
ORIGINAL = runpy.run_path(str(SOURCE / "read.py"))
ROUTE = ORIGINAL["ROUTE"]
LENGTHS = (1, 3, 6)


def corners(partner, spectator=0):
    return (
        (spectator | 1 | partner, 1),
        (spectator | 1, -1),
        (spectator | partner, -1),
        (spectator, 1),
    )


def contrast(values, partner, spectator=0):
    return sum(weight * values[arm] for arm, weight in corners(partner, spectator))


def decode(data, priority):
    roster = data["rosters"][str(priority)]
    entries = {}
    for key, row in data["trials"].items():
        p, travel, stop, cue, mode = key.split("/")
        if p != str(priority) or not mode.startswith("mask"):
            continue
        assert len(row["release"]) == 1
        phases = [row["release"][0], row["transfer"], row["tasks"]]
        records = {int(u): tuple(w.get(u, "") for w in phases) for u in roster}
        legs = []
        prefix = {}
        for window in phases:
            edges, _ = ORIGINAL["read"](window, roster, prefix)
            legs.append(edges)
            prefix = ORIGINAL["append_books"](prefix, window)
        entries[int(travel), stop, int(cue), int(mode[4:])] = records, legs
    return entries


def recipient_balls(roster, chart):
    # Reverse the finite neighbourhood search: start at every nonempty
    # book's possible owner. Every unlisted centre sees empty words.
    balls = [{u: {u} for u in roster}]
    for _ in range(3):
        out = defaultdict(set)
        for center, readers in balls[-1].items():
            for v in (center, *chart[center]):
                out[v].update(readers)
        balls.append(out)
    return balls


def changed_balls(
    entries, balls, low, high, partner, spectator, appointment, stop="None", cue=0
):
    changed = []
    for pool in balls:
        centers = set()
        for center, readers in pool.items():
            places = sorted(readers)
            hist = Counter()
            for length, orientation in ((low, -1), (high, 1)):
                for arm, sign in corners(partner, spectator):
                    words, _ = entries[length, stop, cue, arm]
                    # The other two appointments are common to every setting.
                    view = tuple(
                        (appointment and u == ROUTE[length], *words[u]) for u in places
                    )
                    hist[view] += orientation * sign
            if any(hist.values()):
                centers.add(center)
        changed.append(centers)
    return changed


def score(entries, roster, chart):
    balls = recipient_balls(roster, chart)
    settings = {}
    for length in LENGTHS:
        for partner, spectator in ((2, 0), (4, 0), (6, 0), (2, 4), (4, 2)):
            for stop, cue in (("None", 0), ("0", 0), ("0", 1)):
                budgets, coupons, paths, hits, appointed = {}, {}, {}, {}, {}
                remaining = Counter()
                for mask, w in corners(partner, spectator):
                    _, (release, resume, tasks) = entries[length, stop, cue, mask]
                    paid = release + resume + tasks
                    budgets[mask] = paid.total()
                    for edge, count in paid.items():
                        remaining[edge] += w * count
                    paths[mask] = sum(
                        (release + resume)[arc]
                        for arc in zip(ROUTE, ROUTE[1:])
                        if arc[0] in ROUTE[:length]
                    )
                    witness = (1895, 1890) if partner == 4 else (1843, 332)
                    hits[mask] = tasks[witness]
                    coupons[mask] = paths[mask] * hits[mask]
                    appointed[mask] = release[328, 1841] * int(length == 1)
                # A paid round trip is the only connected directional cost.
                measured = {k: v for k, v in remaining.items() if v}
                assert measured == (
                    {} if spectator else {(328, 1841): -1, (1841, 328): -1}
                )
                if spectator == 0 and partner == 2:
                    pair = 1 | partner
                    assert coupons[pair] == paths[1] * hits[partner]
                    assert contrast(coupons, partner) == (
                        length if stop == "None" or cue else 0
                    )
                    settings[f"{length}/{stop}/{cue}"] = {
                        "paidPairDifference": contrast(budgets, partner),
                        "jointGuideTickets": paths[pair],
                        "pooledPairs": coupons[pair],
                        "separateShotsProduct": paths[1] * hits[partner],
                        "appointmentGatedDifference": contrast(appointed, partner),
                    }
    thresholds = {}
    for low, high in ((1, 3), (3, 6), (1, 6)):
        for partner, spectator in ((2, 0), (4, 0), (6, 0), (2, 4), (4, 2)):
            for known in (False, True):
                changed = changed_balls(
                    entries, balls, low, high, partner, spectator, known
                )
                radius = next(i for i, visible in enumerate(changed) if visible)
                assert radius >= (1 if known else 2)
                if partner == 2 and spectator == 0:
                    thresholds[f"{low}/{high}/{'appointment' if known else 'paid'}"] = {
                        "firstRadius": radius,
                        "centersAtFirstRadius": sorted(changed[radius]),
                    }
        for cue in (0, 1):
            paid = changed_balls(entries, balls[:2], low, high, 2, 0, False, "0", cue)
            assert not any(paid)
    for interval, expected in (("1/3", (2, 1)), ("3/6", (3, 2)), ("1/6", (2, 1))):
        for label, n in zip(("paid", "appointment"), expected):
            assert thresholds[f"{interval}/{label}"]["firstRadius"] == n
    return {
        "work": settings,
        "thresholds": thresholds,
        "centresByRadius": [len(x) for x in balls],
    }


def matched_appointments(data, original, priority, chart):
    roster = data["rosters"][str(priority)]
    assert data["appointment"] == [374, 380, 353, 1843, 1895]
    assert all(chart[int(u)] == view[0] for u, view in roster.items())
    entries = {}
    counts = {}
    for length in LENGTHS:
        cashiers, task_counts, one_hop, guide, companion = {}, {}, {}, {}, {}
        total = Counter()
        for mask, w in corners(2):
            row = data["trials"][f"{priority}/{length}/{mask}"]
            assert (
                row["release"]
                == original["trials"][f"{priority}/{length}/None/0/mask{mask}"][
                    "release"
                ][0]
            )
            release, _ = ORIGINAL["read"](row["release"], roster)
            tasks, _ = ORIGINAL["read"](row["tasks"], roster, row["release"])
            for edge, n in (release + tasks).items():
                total[edge] += w * n
            words = {
                int(u): (row["release"].get(u, ""), "", row["tasks"].get(u, ""))
                for u in roster
            }
            entries[length, "None", 0, mask] = words, (release, Counter(), tasks)
            cashiers[mask] = tasks[ROUTE[length], ROUTE[length + 1]]
            task_counts[mask] = tasks.total()
            one_hop[mask] = int(release[328, 1841] == 0) * tasks[374, 371]
            guide[mask] = sum(release[edge] for edge in zip(ROUTE[:length], ROUTE[1:]))
            companion[mask] = tasks[1843, 332]
        assert {edge: n for edge, n in total.items() if n} == {
            (328, 1841): -1,
            (1841, 328): -1,
        }
        counts[str(length)] = {
            "blankTaskPayments": task_counts[0],
            "jointTaskPayments": task_counts[3],
            "blankAtSelectedWitness": cashiers[0],
            "jointAtSelectedWitness": cashiers[3],
            "connectedTotalPayments": sum(total.values()),
            "oneHopCoincidence": contrast(one_hop, 2),
            "connectedCrossSitePairs": contrast(
                {m: guide[m] * companion[m] for m in guide}, 2
            ),
            "independentGuideTimesCompanion": guide[1] * companion[2],
        }
        assert (
            counts[str(length)]["connectedCrossSitePairs"]
            == guide[1] * companion[2]
            == length
        )
    assert [counts[str(length)]["blankTaskPayments"] for length in LENGTHS] == [0, 3, 7]
    assert [counts[str(length)]["blankAtSelectedWitness"] for length in LENGTHS] == [
        0,
        1,
        1,
    ]
    assert [counts[str(length)]["oneHopCoincidence"] for length in LENGTHS] == [0, 1, 1]
    balls = recipient_balls(set(map(int, roster)), chart)
    radii = {}
    for low, high in ((1, 3), (3, 6), (1, 6)):
        changed = changed_balls(entries, balls, low, high, 2, 0, False)
        radii[f"{low}/{high}"] = next(i for i, yes in enumerate(changed) if yes)
    assert radii == {"1/3": 1, "3/6": 2, "1/6": 1}
    return {"cashiers": counts, "firstPaidRadius": radii, "arms": len(data["trials"])}


def check():
    assert ORIGINAL["score"]()["verifiedExposures"] == 260
    data = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    held = json.loads(gzip.decompress((HERE / "matched.json.gz").read_bytes()))
    chart = {
        int(k): v for k, v in json.loads((HERE / "collar.json").read_bytes()).items()
    }
    results = []
    for priority in (0, 1):
        roster = {
            int(k): doors for k, (doors, _) in data["rosters"][str(priority)].items()
        }
        assert all(chart[u] == r for u, r in roster.items())
        result = score(decode(data, priority), roster, chart)
        result["matched"] = matched_appointments(held, data, priority, chart)
        results.append(result)
    assert results[0] == results[1]
    return {"receiptExposures": 260, "workingSeparations": [5, 7, 10], **results[0]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(check(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "260 exposures. Connected-work and local-notebook bounds verified at all three working separations."
    )
