"""Acquire equal-dose preparations, then actually fund and read each comparison probe."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[1] / "four_body_field")]
from books import prepare_witness, settle
from divisors import equal_dose_divisors
from source import predict


def paid_probe(bank, source, sites, near, detailed=False):
    run = settle(bank, [source])
    credit = {u: int(bank.credit[u]) for u in sites}
    cut = {u: credit[u] + int(bank.debit[u]) for u in sites}
    words = {u: run.words(u)[cut[u]:].tolist() for u in sites}
    used = Counter()
    sent = Counter()
    path = []
    records = []
    payer = source
    while payer in near:
        word = words[payer][used[payer]]
        door = word & 7
        assert door < 3
        used[payer] += 1
        sent[payer, door] += 1
        target = near[payer][door]
        ordinal = int(bank.sent[payer, door]) + sent[payer, door]
        receipt = None
        if target in near:
            received = words[target][used[target]]
            slot = bank.priority[target].tolist().index(payer)
            assert (received & 7, received >> 3) == (3 + slot, word >> 3)
            used[target] += 1
            credit[target] += 1
            if detailed:
                previous = np.count_nonzero((bank.words(target) & 7) == 3 + slot)
                assert previous + sent[payer, door] == ordinal
                receipt = [cut[target] + used[target], credit[target], received]
        if detailed:
            records.append([
                payer, door, target, cut[payer] + used[payer], credit[payer],
                ordinal, word, receipt,
            ])
        path.append(str(door))
        payer = target
    assert payer == int(bank.a.sink)
    assert all(used[u] == len(words[u]) for u in sites)
    return "".join(path), records


def release(bank, donor, dose):
    return settle(bank, {donor: dose}) if dose else bank


def collect(bank, donor, dose, sites, near, opening_doors):
    finished = release(bank, donor, dose)
    forecasts = opening_doors.copy()
    for _ in range(dose):
        forecasts, _ = predict(donor, forecasts, near)
    probes = [paid_probe(finished, u, sites, near)[0] for u in sites]
    assert [int(path[0]) for path in probes] == [forecasts[u] for u in sites]
    return finished, probes


def acquisition(bank, seeded, sites, near):
    records = {}
    for u in sites:
        cut = int(bank.credit[u] + bank.debit[u])
        suffix = seeded.words(u)[cut:]
        if len(suffix):
            records[str(u)] = {
                "openingEntry": cut, "openingCredit": int(bank.credit[u]),
                "openingSent": bank.sent[u].tolist(), "words": suffix.tobytes().hex(),
            }
    exits = {
        str(u): int(seeded.sent[u, near[u].index(bank.a.sink)]
                    - bank.sent[u, near[u].index(bank.a.sink)])
        for u in sites if bank.a.sink in near[u]
    }
    return records, exits


def run_seed(seed, near, predicted):
    bank, witness = prepare_witness(seed)
    sites = sorted(near)
    assert near == {u: bank.near[u].tolist() for u in sites}
    assert sites == np.flatnonzero(bank.a.active).tolist()
    opening_doors = {u: int(paid_probe(bank, u, sites, near)[0][0]) for u in sites}
    singles = {}
    for donor in sites:
        _, singles[donor] = collect(bank, donor, 1, sites, near, opening_doors)
    distances = Counter()
    route_matches = Counter()
    for u, v in combinations(sites, 2):
        paths = list(zip(singles[u], singles[v], strict=True))
        distances[sum(a[0] != b[0] for a, b in paths)] += 1
        route_matches[sum(a == b for a, b in paths)] += 1
    assert min(distances) >= 1 and sum(distances.values()) == len(sites) * (len(sites) - 1) // 2
    minimum = predicted["minimumDose"]
    donors = predicted["selectedPair"]
    assert minimum <= 2048
    comparisons = []
    archived = {}
    for dose in sorted({1, minimum - 1, minimum, minimum + 1}):
        arms = [collect(bank, donor, dose, sites, near, opening_doors) for donor in donors]
        (left, first), (right, other) = arms
        if dose == 1:
            assert [first, other] == [singles[u] for u in donors]
        differing = [u for u, a, b in zip(sites, first, other, strict=True) if a[0] != b[0]]
        equal_routes = [u for u, a, b in zip(sites, first, other, strict=True) if a == b]
        if dose == minimum:
            assert not differing and equal_routes == sites
            for u in sites:
                cycles = predicted["extraFullTurnsAtMinimum"].get(str(u), 0)
                assert np.all(left.sent[u] - right.sent[u] == cycles)
        else:
            assert differing
        selected = max(sites, key=lambda u: len(first[sites.index(u)]))
        acquisitions, exits = zip(*(acquisition(bank, trial, sites, near) for trial, _ in arms), strict=True)
        assert all(sum(row.values()) == dose for row in exits)
        detailed = [paid_probe(trial, selected, sites, near, detailed=True) for trial, _ in arms]
        assert [p for p, _ in detailed] == [first[sites.index(selected)], other[sites.index(selected)]]
        comparisons.append({
            "dose": dose, "differentFirstDoors": differing, "equalCompleteRoutes": equal_routes,
            "collectionByPayer": exits, "heldProbeStation": selected,
            "heldProbeLengths": [len(p) for p, _ in detailed],
            "firstPayment": [r[0] for _, r in detailed],
            "lastPayment": [r[-1] for _, r in detailed],
        })
        archived[str(dose)] = {
            "routes": [first, other], "sourceBooks": acquisitions,
            "heldProbe": [r for _, r in detailed],
        }
    return {
        "seed": seed, "observer0OpeningCredit": int(witness["afterProbeCredit"]),
        "unequalFirstDoorHistogram": dict(sorted(distances.items())),
        "equalCompleteRouteHistogram": dict(sorted(route_matches.items())),
        "selectedPairComparisons": comparisons,
    }, {"singleDoseRoutesBySource": singles, "comparisons": archived}


def artifact(path, value, record):
    if path.suffix == ".gz":
        raw = json.dumps(value, separators=(",", ":")).encode()
        if record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    else:
        raw = json.dumps(value, indent=2) + "\n"
        if record:
            path.write_text(raw)
        assert path.read_text() == raw


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    archive = HERE.parent / "books.json.gz"
    prior = json.loads(gzip.decompress(archive.read_bytes()))
    neighbours = [
        {int(u): book["near"] for u, book in cohort["opening"].items()} for cohort in prior
    ]
    assert len(neighbours) == 2 and neighbours[0] == neighbours[1]
    near = neighbours[0]
    prediction = equal_dose_divisors(near)
    print("Before funding:", prediction["selectedPair"], prediction["minimumDose"], flush=True)
    summaries, details = [], []
    for seed in (1901, 1879):
        summary, full = run_seed(seed, near, prediction)
        summaries.append(summary)
        details.append(full)
        print(seed, [(s["dose"], len(s["differentFirstDoors"]), len(s["equalCompleteRoutes"]))
                     for s in summary["selectedPairComparisons"]], flush=True)
    artifact(HERE / "paid-books.json.gz", details, args.record)
    summary = {"openingArchiveSHA256": sha256(archive.read_bytes()).hexdigest(),
               "near": near, "prediction": prediction, "trials": summaries}
    artifact(HERE / "readings.json", summary, args.record)


if __name__ == "__main__":
    main()
