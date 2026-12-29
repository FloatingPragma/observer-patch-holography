"""Compare native pre-source books to the eight joint outcomes at 4 and 43."""

from collections import Counter
from itertools import combinations
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def groups(values):
    result = {}
    for index, val in enumerate(values):
        result.setdefault(val, []).append(index)
    return list(result.values())


def partition_witness(words, joint):
    classes = groups(words)
    label = {mask: i for i, cell in enumerate(classes) for mask in cell}
    exact = all(any(set(c) <= set(j) for j in joint) for c in classes)
    totals = [Counter(label[m] for m in cell) for cell in joint]
    doubled = []
    for i, j in combinations(range(len(joint)), 2):
        a, b = sorted([i, j], key=lambda k: len(joint[k]))
        if totals[b] == totals[a] + totals[a]:
            doubled.append([joint[b], joint[a]])
    return dict(
        localClasses=classes, identifiesJointClass=exact, twiceTheAdmission=doubled
    )


def local_book(bank, h):
    # Compare the actual object, including contact IDs, payload and native
    # witness annotations. Canonical bytes are equality keys, not digests.
    book = list(bank.journal(h))
    end = int(bank.credit[h] + bank.debit[h])
    assert book[-1]["version"] == end
    funds = tuple(
        (v, tuple(amts))
        for (home, v), amts in sorted(bank.funding_log.items())
        if home == h
    )
    assert all(v <= end for v, _ in funds)
    return (json.dumps(book, sort_keys=True, separators=(",", ":")), funds)


def run():
    original = run_path(str(HERE / "acquire.py"))
    rig, radial = original["rig"], original["radial"]
    source = json.loads((HERE.parents[1] / "volume_variation/joint.json").read_text())
    partitions = [
        groups(zip(side["4"], side["43"], strict=True)) for side in source.values()
    ]
    assert partitions[0] == partitions[1] and len(partitions[0]) == 8
    joint = partitions[0]
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    head = rig["point"](cold)
    pairs = radial["switches"](cold)
    schedules = {}
    prefixes = {}
    budgets = {}
    gate_books = {arm: [] for arm in source}
    with gzip.open(HERE / "gate-books.json.gz", "rt") as f:
        ref = json.load(f)
    for key, sites, cuts, rim, prior, _, raw in rig["cases"]():
        seed, mask, arm = key.split("/")
        if seed != "1500" or arm not in source:
            continue
        schedule = {phase: rig["funding"](raw[phase]) for phase in ("early", "late")}
        assert schedules.setdefault(arm, schedule) == schedule
        region, gates = cuts[8][0], rim
        if arm not in budgets:
            wired = rig["wiring"](sites, gates)
            budget = Counter(
                {h: 3 * (rig["SEAL"] * n + rig["TOTAL"]) for h, n in wired[2].items()}
            )
            budget[43] += 25
            budget.update(schedule["early"] + schedule["late"] + list(rig["callers"]))
            budget.update({h: 5 for h in gates})
            budgets[arm] = budget
        mask = int(mask)
        assert prefixes.setdefault(mask, prior) == prior
    assert set(prefixes) == set(range(16))
    donors = sorted(
        {h for sched in schedules.values() for phase in sched.values() for h in phase}
    )
    rows = {h: [] for h in donors}
    for mask in range(16):
        bank = radial["settle"](
            cold, [pair[(mask >> j) & 1] for j, pair in enumerate(pairs)]
        )
        assert rig["since"](bank, head) == prefixes[mask]
        assert not hasattr(bank, "instrument")
        for h in donors:
            rows[h].append(local_book(bank, h))
        for arm, schedule in schedules.items():
            fresh = radial["reserve"](bank, budgets[arm])
            rig["take"](fresh, {h: 2 for h in gates}, limit=0)
            assert schedule["early"][:2] == [0, 2]
            rig["native"]["cohort"](fresh, region, [0])
            version = int(fresh.debit[2] + fresh.credit[2])
            rig["take"](fresh, [2], limit=0)
            assert fresh.funding_log[2, version][-1] == 1 and fresh.stock[2] == 2
            assert all(
                ref[f"{arm}/{mask}/{gate}"]["grantAt2"] == version
                for gate in ("twelve", "eleven-other", "thirteen", "eleven-first")
            )
            gate_books[arm].append(local_book(fresh, 2))
    return dict(
        switches=pairs,
        atDecisionOf2={
            arm: partition_witness(books, joint) for arm, books in gate_books.items()
        },
        sourceSchedules=schedules,
        jointClasses=joint,
        donors={str(h): partition_witness(row, joint) for h, row in rows.items()},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = run()
    assert set(data["donors"]) == {"0", "2", "4", "6", "26", "30", "62"}
    assert all(
        not r["identifiesJointClass"] and r["twiceTheAdmission"]
        for r in data["donors"].values()
    )
    path = HERE / "donor-prefixes.json"
    text = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    for h, res in data["donors"].items():
        print(
            h,
            res["identifiesJointClass"],
            res["twiceTheAdmission"][:1],
            res["localClasses"],
        )
