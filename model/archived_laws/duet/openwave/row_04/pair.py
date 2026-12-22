"""OW-04 retrospective control on two released reserve halves.

Run pair.py to check the saved projection. To compare against the original
archives add --extract DIR, where DIR contains watch_runs and balanced_runs.
Only --extract DIR --write creates the projection and receipt.
"""

import argparse
from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import gzip
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
INPUT = HERE / "pair_inputs.json.gz"
RECEIPT = HERE / "pair.json"
PINS = {
    "watch_runs": "8e3019319e1651d1c2a5158a3c85cd02e19f69da9ee43b8ccdd24e7df2e896ad",
    "balanced_runs": "54a6cd00b44ab622e3fda06e3d79b886de149ca7ed4aa730941a30c0aa9af842",
}


def encode(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def project(rows, sign):
    """Check each local tape including waits. Keep every reserve change."""
    histories = defaultdict(list)
    payments = []
    strict = []
    for row in rows:
        homes = row["homes"]
        before = row["before"]["reserve2"]
        after = row["after"]["reserve2"]
        for i, home in enumerate(homes):
            answer = row["quantum"][i]
            assert answer["home"] == home and answer["kind"] == "readiness"
            assert answer["answer"] in ("ready", "wait")
            histories[home].append(
                (
                    row["local_counts"][i],
                    row["ticks"][i],
                    answer["answer"],
                    before[i],
                    after[i],
                )
            )
        if row["outcome"] == "strict":
            assert homes == [5, 19] and row["after"]["electric"] == [sign]
            assert row["before"]["load"] == [1 - sign, 1 + sign]
            assert before == [6, 6] and after == [7, 7]
            strict.append(row)
        elif row["outcome"] == "transferred":
            assert row["kind"] == "reserve"
            assert all(answer["answer"] == "ready" for answer in row["quantum"])
            payments.append(
                dict(
                    homes=homes,
                    versions=row["local_counts"],
                    ticks=row["ticks"],
                    before=before,
                    after=after,
                )
            )
        else:
            assert before == after
    assert len(strict) == 1
    for events in histories.values():
        ticks, price = 0, 6
        for n, (version, clock, answer, before, after) in enumerate(sorted(events), 1):
            ticks += int(answer == "ready")
            assert (version, clock, before) == (n, ticks, price)
            price = after
    # Discard the serial execution order even in the stored projection.
    return sorted(payments, key=lambda row: (row["homes"], row["versions"]))


def extract(root):
    result = {}
    for group, pin in PINS.items():
        base = root / group
        blob = (base / "manifest.json").read_bytes()
        assert sha256(blob).hexdigest() == pin
        manifest = json.loads(blob)
        transfers = {}
        for name, entry in manifest["runs"].items():
            packet = (base / name).read_bytes()
            assert sha256(packet).hexdigest() == entry["archive_hash"]
            original = json.loads(gzip.decompress(packet))
            rows = original["journal"]
            assert original["delivered"] == entry["delivered"] == 20
            assert len(rows) == entry["comparisons"]
            assert sha256(encode(rows)).hexdigest() == entry["journal_hash"]
            transfers[name] = project(rows, entry["sign"])
        result[group] = dict(manifest=manifest, transfers=transfers)
    return encode(result)


def classify(rows, neighbors):
    """Read the first post-release payment at each holder on its own tape."""
    histories = defaultdict(list)
    for i, row in enumerate(rows):
        a, b = row["homes"]
        assert b in neighbors[a]
        assert sorted(x - y for x, y in zip(row["after"], row["before"], strict=True)) == [-1, 1]
        for j, home in enumerate(row["homes"]):
            histories[home].append((row["versions"][j], i, j))

    # The only inputs to the order are shared reports and local versions.
    parents = {i: set() for i in range(len(rows))}
    for home, events in histories.items():
        price = 7 if home in (5, 19) else 6
        tick, version, previous = 0, 0, None
        for v, i, j in sorted(events):
            row = rows[i]
            t = row["ticks"][j]
            assert 0 < t - tick <= v - version
            assert row["before"][j] == price
            price = row["after"][j]
            assert 6 <= price <= 8
            if previous is not None:
                parents[i].add(previous)
            previous, tick, version = i, t, v

    past = {}
    for i in TopologicalSorter(parents).static_order():
        past[i] = parents[i].union(*(past[p] for p in parents[i]))
    splits = {i for i, row in enumerate(rows) if 8 in row["before"]}
    (launch,) = [i for i in splits if splits - {i} <= past[i]]
    opening = rows[launch]
    assert opening["after"] == [7, 7]
    free = set(parents) - past[launch] - {launch}
    assert all(launch in past[i] for i in free)
    (close,) = [i for i in free if 8 in rows[i]["after"]]
    assert free - {close} <= past[close]

    heads = []
    delays = []
    for j, home in enumerate(opening["homes"]):
        _, i, pos = min(event for event in histories[home] if event[1] in free)
        heads.append(i)
        delays.append(rows[i]["ticks"][pos] - opening["ticks"][j])
    direct = heads[0] == heads[1]
    assert direct == (free == {close})
    # Concurrent exits have no preferred order. Every possible first exit
    # moves one half to an empty neighbor two contacts from the other half.
    for i in free:
        if past[i] & free:
            continue
        row = rows[i]
        assert i in heads
        if direct:
            assert row["before"] == [7, 7] and i == close
        else:
            assert sorted(row["before"]) == [6, 7]
            holder = row["homes"][row["before"].index(7)]
            target = row["homes"][row["before"].index(6)]
            (other,) = set(opening["homes"]) - {holder}
            assert target != other and target not in neighbors[other]
    return tuple(opening["homes"]), direct, delays


def summarize(groups):
    result = {}
    total = 0
    for group, pin in PINS.items():
        manifest = groups[group]["manifest"]
        raw = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()
        assert sha256(raw).hexdigest() == pin
        files = groups[group]["transfers"]
        assert files.keys() == manifest["runs"].keys()
        neighbors = defaultdict(set)
        for rows in files.values():
            for row in rows:
                a, b = row["homes"]
                neighbors[a].add(b)
                neighbors[b].add(a)
        assert set(neighbors) == set(range(20))
        assert all(len(adj) == 3 for adj in neighbors.values())
        assert all(not (adj & neighbors[h]) for adj in neighbors.values() for h in adj)
        openings = Counter()
        direct = 0
        delays = []
        for name, rows in files.items():
            edge, immediate, ticks = classify(rows, neighbors)
            assert (edge, immediate, ticks) == classify(rows[::-1], neighbors)
            assert list(edge) == manifest["runs"][name]["edge"]
            openings[edge] += 1
            direct += immediate
            delays.extend(ticks)
        assert len(openings) == 30 and set(openings.values()) == {4}
        total += direct
        result[group] = dict(
            trials=len(files),
            immediate_reunions=direct,
            escapes=len(files) - direct,
            first_local_payment_ticks=dict(
                minimum=min(delays), median=median(delays), maximum=max(delays)
            ),
        )
    # Each orientation has the same chance to be offered. From a side
    # four outward moves require p7 p6, two reunions require p7 squared.
    escape = 2 / (2 + exp(-1 / 32))
    fraction = (240 - total) / 240
    return dict(
        law="ExponentialRepair, settled L0, two reserve halves",
        scope="Retrospective comparison up to first reunion, contact adjacency only",
        archive_manifests=PINS,
        archives=result,
        elapsed="Ready ticks since split through each launch holder's first subsequent payment",
        trials=240,
        immediate_reunions=total,
        escapes=240 - total,
        observed_escape_fraction=fraction,
        predicted_escape_fraction=round(escape, 12),
        predicted_fraction_sd_independent_trials=round(sqrt(escape * (1 - escape) / 240), 12),
    )


def receipt_for(raw):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    receipt = summarize(json.loads(raw))
    receipt["projection_sha256"] = sha256(raw).hexdigest()
    return receipt


def verify():
    receipt = receipt_for(gzip.decompress(INPUT.read_bytes()))
    if receipt != json.loads(RECEIPT.read_text()):
        raise ValueError("Pair receipt differs from the delivered records")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.extract:
        parser.error("--write requires --extract")
    if args.extract:
        raw = extract(args.extract)
        receipt = receipt_for(raw)
        if args.write:
            INPUT.write_bytes(gzip.compress(raw, mtime=0))
            RECEIPT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        else:
            assert raw == gzip.decompress(INPUT.read_bytes())
            assert receipt == verify()
    else:
        receipt = verify()
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
