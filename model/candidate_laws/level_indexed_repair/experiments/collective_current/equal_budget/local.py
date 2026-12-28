"""Can the sole local witness lose the reading under identical further funding?"""

import argparse
from collections import Counter
import gzip
from itertools import combinations
import json

from measure import HERE, artifact, paid_probe, predict, prepare_witness, release


def advance_on_paid_route(site, paid, opening, near):
    next_doors = opening.copy()
    counts = Counter()
    for word in paid:
        door = int(word)
        assert next_doors[site] == door
        counts[site] += 1
        next_doors[site] = (door + 1) % 3
        site = near[site][door]
    assert site not in near
    return next_doors, counts


def survey(routes, near):
    sites = sorted(near)
    doors = {u: {s: int(p[0]) for s, p in zip(sites, route, strict=True)}
             for u, route in routes.items()}
    count = Counter()
    candidates = []
    for a, b in combinations(sites, 2):
        differences = [u for u in sites if doors[a][u] != doors[b][u]]
        if len(differences) != 1:
            continue
        witness, = differences
        count["singleStationPairs"] += 1
        for index, site in enumerate(sites):
            count["matchedFurtherExposures"] += 1
            new = [advance_on_paid_route(site, routes[s][index], doors[s], near)[0]
                   for s in (a, b)]
            changed = [u for u in sites if new[0][u] != new[1][u]]
            assert changed
            if witness in changed:
                continue
            count["oldFirstDoorAgrees"] += 1
            same = predict(witness, new[0], near)[1] == predict(witness, new[1], near)[1]
            count["oldFullRouteAgrees"] += int(same)
            # Prefer a full-route match then increasing pair and common source.
            candidates.append(((not same, a, b, site), witness, changed, new))
    if not candidates:
        return dict(count), None
    (_, a, b, common), witness, changed, new = min(candidates, key=lambda v: v[0])
    return dict(count), (a, b, common, witness, changed, new)


def acquire(seed, archived, near):
    sites = sorted(near)
    history = {int(u): r for u, r in archived["singleDoseRoutesBySource"].items()}
    counts, chosen = survey(history, near)
    if chosen is None:
        return {"seed": seed, "counts": counts, "example": None}
    a, b, common, witness, changed, forecasts = chosen
    bank, _ = prepare_witness(seed)
    arms = []
    new_witness = min(changed)
    for s, expectation in zip((a, b), forecasts, strict=True):
        pre = release(bank, s, 1)
        before_path, before_books = paid_probe(pre, witness, sites, near, detailed=True)
        assert before_path == history[s][sites.index(witness)]
        matched_path, matched_books = paid_probe(pre, common, sites, near, detailed=True)
        assert matched_path == history[s][sites.index(common)]
        after = release(pre, common, 1)
        checked = {u: paid_probe(after, u, sites, near)[0] for u in sites}
        assert {u: int(p[0]) for u, p in checked.items()} == expectation
        new_read = {}
        for u in (witness, new_witness):
            route, actual = paid_probe(after, u, sites, near, detailed=True)
            assert route == checked[u]
            new_read[str(u)] = {"doors": route, "first": actual[0], "last": actual[-1]}
        arms.append({"source": s, "priorWitnessFirst": before_books[0],
                     "matchedFurtherFirst": matched_books[0], "matchedFurtherLast": matched_books[-1],
                     "nextDoors": [expectation[u] for u in sites], "nextProbe": new_read})
    return {"seed": seed, "counts": counts,
            "example": {"originalWitness": witness, "firstDifferingStationNow": new_witness,
                        "differingStationsNow": changed, "commonFurtherSource": common, "arms": arms}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    readings = json.loads((HERE / "readings.json").read_text())
    near = {int(u): v for u, v in readings["near"].items()}
    native = json.loads(gzip.decompress((HERE / "paid-books.json.gz").read_bytes()))
    rows = [acquire(t["seed"], d, near) for t, d in zip(readings["trials"], native, strict=True)]
    artifact(HERE / "local.json", rows, args.record)
    for row in rows:
        example = row["example"]
        print(row["seed"], row["counts"],
              None if example is None else (example["originalWitness"], example["differingStationsNow"]))
