"""Decode a single freely moving surplus from sender and recipient words."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def trace(words, caller, sites, sink):
    books = {int(h): bytes.fromhex(w) for h, w in words.items()}
    offsets = Counter()
    contacts = []
    home = caller
    while home != sink:
        out = books[home][offsets[home]]
        offsets[home] += 1
        door = out & 7
        assert door < 3
        nxt = sites[home]["near"][door]
        if nxt != sink:
            incoming = books[nxt][offsets[nxt]]
            offsets[nxt] += 1
            assert (incoming & 7) == 3 + sites[nxt]["priority"].index(home)
            assert (incoming >> 3) == (out >> 3)
        contacts.append((home, nxt, out))
        home = nxt
    assert offsets == {h: len(w) for h, w in books.items()}
    return contacts


def observations():
    record = load(HERE / "books.json.gz")
    geometry = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): value for h, value in geometry["sites"].items()}
    assert geometry["sink"] == record["sink"]
    routes = load(HERE.parent / "chords/books.json.gz")["routes"]
    peers = {}
    for row in routes.values():
        a, b = row["path"][0], row["path"][-1]
        peers.setdefault(a, set()).add(b)
        peers.setdefault(b, set()).add(a)
    assert sorted(peers) == record["markers"] and all(
        len(v) == 2 for v in peers.values()
    )
    results = {}
    for source, prep in record["sources"].items():
        readings = {}
        for caller, targets in peers.items():
            pre = {
                h: bytes.fromhex(prep["words"].get(str(h), ""))
                for h in [caller, *targets]
            }
            caller_credit, counts = prep["starts"][str(caller)]
            sent = counts.copy()
            for release, words in enumerate(prep["trials"][str(caller)], 1):
                path = trace(words, caller, sites, record["sink"])
                first = path[0][2]
                door = first & 7
                launch = (caller, door, sent[door] + 1, first >> 3)
                seen, returned = {}, {}
                elapsed = 0
                for u, v, out in path:
                    if u == caller:
                        sent[out & 7] += 1
                    if v in targets and v not in seen:
                        seen[v] = sites[v]["near"].index(u)
                    if v == caller:
                        elapsed += 1
                        for target in seen:
                            returned.setdefault(target, elapsed)
                for target in targets:
                    readings[caller, target, release] = (
                        seen.get(target),
                        returned.get(target),
                        launch,
                        caller_credit,
                        pre[target],
                        pre[caller],
                    )
                caller_credit += elapsed
                for h in pre:
                    pre[h] += bytes.fromhex(words.get(str(h), ""))
        results[source] = readings
    return results


def branch_witness():
    record = load(HERE / "books.json.gz")
    geometry = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): value for h, value in geometry["sites"].items()}
    branches, histories = [], []
    for source in ("9", "6"):
        arm = record["sources"][source]
        trains = arm["trials"]["25"]
        path = trace(trains[6], 25, sites, record["sink"])
        branches.append(path)
        histories.append([arm["words"], *trains[:6]])
    index = next(i for i, (a, b) in enumerate(zip(*branches)) if a != b)
    previous = []
    for path, history in zip(branches, histories):
        home, nxt, word = path[index]
        issues = [
            w & 7
            for local in history
            for w in bytes.fromhex(local.get(str(home), ""))
            if w & 7 < 3
        ]
        issues.extend(w & 7 for u, v, w in path[:index] if u == home)
        assert (issues[-1] + 1) % 3 == word & 7
        previous.append(issues[-1])
    assert index == 28 and previous == [2, 0]
    assert [(u, v) for u, v, w in (path[index] for path in branches)] == [
        (9, 18),
        (9, 20),
    ]
    return {
        "commonTransfers": index,
        "payer": 9,
        "previousDoors": previous,
        "nextPayees": [18, 20],
    }


def compare():
    arms = observations()
    report = {
        "totals": {},
        "comparisons": {},
        "examples": {},
        "controlledFork": branch_witness(),
    }
    for source, rows in arms.items():
        report["totals"][source] = dict(
            enrolled=len(rows),
            heard=sum(a[0] is not None for a in rows.values()),
            returned=sum(a[1] is not None for a in rows.values()),
        )
    for before, after in [("9", "4"), ("9", "6"), ("4", "6")]:
        group = before + "-" + after
        counts = Counter()
        examples = {}
        for key in sorted(arms[before]):
            a, b = arms[before][key], arms[after][key]
            counts["enrolled"] += 1
            if a[0] is None or b[0] is None:
                continue
            counts["bothHeard"] += 1
            changed_direction = a[0] != b[0]
            counts["changedFirstDoor"] += changed_direction
            if a[1] is None or b[1] is None:
                continue
            counts["bothReturned"] += 1
            changed_time = a[1] != b[1]
            counts["changedDelayOnReturns"] += changed_time
            counts["changedDoorOnReturns"] += changed_direction
            both = changed_direction and changed_time
            counts["changedBoth"] += both
            controls = a[2] == b[2] and a[4] == b[4]
            counts["bothChangedWithControls"] += both and controls
            counts["bothChangedSameCallerAndTargetPrior"] += (
                both and controls and a[5] == b[5]
            )
            for label, flag in (
                ("bothChanged", both),
                ("strict", both and controls),
                ("pairedReturn", True),
            ):
                if flag and label not in examples:
                    examples[label] = {
                        "callerTargetRelease": key,
                        before: a[:4],
                        after: b[:4],
                        "sameTargetPrior": a[4] == b[4],
                        "sameCallerPrior": a[5] == b[5],
                    }
        report["comparisons"][group] = dict(counts)
        report["examples"][group] = examples
    return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    output = json.dumps(compare(), sort_keys=True, indent=2) + "\n"
    path = HERE / "results.json"
    if args.record:
        path.write_text(output)
    assert path.read_text() == output
    print(output)
