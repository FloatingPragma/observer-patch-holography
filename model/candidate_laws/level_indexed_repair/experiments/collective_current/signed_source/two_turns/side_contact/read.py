"""Read side contacts, fork issues, calibrated work and the post-window source meter."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import product
import json
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
original = runpy.run_path(str(HERE.parent / "read.py"))
read_books = original["read_books"]
TASK, WITNESS, CLOSE = original["TASK"], original["WITNESS"], original["CLOSE"]
F, G = original["F"], original["G"]
BYSTANDERS = original["BYSTANDERS"]
SOURCES = original["SOURCES"]
PILOT = (33363969, 33363974, 33363971)
DIVERSION = 33360900


def reading(row, roster, offsets):
    setup, _ = read_books(row["setup"], roster)
    science, paid = defaultdict(list), Counter()
    work_by_stage = []
    for block in row["science"]:
        local, transfers = read_books(block, roster)
        paid.update(transfers)
        work_by_stage.append(tuple(transfers[t, u, 0] for t, u in zip(TASK, WITNESS)))
        for u, events in local.items():
            science[u].extend(events)
    closing, _ = read_books(row["closing"], roster)
    assert not any(tag for _, _, tag in paid)
    work = []
    for witness, task, closer in zip(WITNESS, TASK, CLOSE):
        events = setup.get(witness, []) + science[witness] + closing[witness]
        receipts = [u for kind, u, _ in events if kind == "in"]
        assert receipts[-1] == closer and all(u == task for u in receipts[:-1])
        work.append(len(receipts) - 1)

    mode, donor, active = row["mode"], row["source"], row["contact"]
    pilot_active = mode in ("pilot", "pilotFirst", "joint", "scienceFirst")
    for u, v in zip(PILOT, PILOT[1:]):
        assert paid[u, v, 0] == pilot_active
    assert paid[PILOT[-1], TASK[0], 0] == (pilot_active and active)
    assert paid[PILOT[-1], DIVERSION, 0] == (pilot_active and not active)
    assert not [e for e in science[DIVERSION] if e[0] == "out"]
    assert paid[33358346, 33358363, 0] == (donor is not None)
    assert paid[F, original["FIRST"][0], 0] == (donor is not None)

    # Recover the source calibration from the first new issues of the 85 reporters.
    read_books(row["probe"], roster)
    x, y = row["bystanders"]
    grants = Counter([original["FIRST"][0], G if row["right"] else TASK[0],
                      BYSTANDERS[0][x], BYSTANDERS[1][y], *CLOSE])
    if donor is not None:
        grants[donor] += 1
    if pilot_active:
        grants[PILOT[0]] += 1
    if mode in ("task0", "task1"):
        grants[TASK[int(mode[-1])]] += 1
    total = 0
    for u, table in offsets.items():
        balance = grants[u]
        for block in (setup, science, closing):
            balance += sum(1 if k == "in" else -1 for k, _, _ in block.get(u, []))
        assert balance == 0
        side = next(w % 8 for w in bytes.fromhex(row["probe"][str(u)]) if w % 8 < 3)
        total += table[side]
    left_intake = [u for kind, u, _ in science[TASK[0]] if kind == "in"]
    # Record both observer clocks from compact books, including the fork's setup issue.
    left_setup_credit = sum(k == "in" for k, _, _ in setup.get(TASK[0], []))
    fork_issue = [u for k, u, _ in science[G] if k == "out"]
    if active and not row["right"] and mode in ("pilotFirst", "scienceFirst"):
        assert work_by_stage == [(1, 0), (0, 1)]
    return tuple(work), paid, left_intake, left_setup_credit, fork_issue, total % 3


def run():
    with gzip.open(HERE / "books.json.gz") as stream:
        archive = json.load(stream)
    with gzip.open(HERE.parent / "books.json.gz") as stream:
        earlier = json.load(stream)
    original_science = {
        (r["priority"], r["turns"][1], tuple(r["bystanders"]), int(r["mode"])): r["science"]
        for r in earlier["exposures"]
        if not r["turns"][0] and not r["tagged"] and r["mode"].isdecimal()
    }
    weights, offsets = original["meter"](
        archive["rosters"][0], archive["support"], archive["reporters"]
    )
    scores = {}
    for row in archive["exposures"]:
        key = (row["priority"], row["contact"], row["right"], tuple(row["bystanders"]),
               row["source"], row["mode"])
        assert key not in scores
        scores[key] = reading(row, archive["rosters"][row["priority"]], offsets)
        if row["mode"] == "science":
            earlier_key = (row["priority"], row["right"], tuple(row["bystanders"]), row["source"])
            assert row["science"] == [original_science[earlier_key]]

    table = {}
    schedule_checks = 0
    for priority, contact, right, bystanders in product(
        (0, 1), (0, 1), (0, 1), ((0, 0), (1, 0), (1, 1)),
    ):
        def get(mode, donor=None):
            return scores[priority, contact, right, bystanders, donor, mode]

        def calibration(mode):
            return scores[priority, contact, right, (0, 0), None, mode][-1]

        blank, pilot = get("blank"), get("pilot")
        assert blank[0] == (0, 0) and pilot[0] == (contact, 0)
        assert get("task0")[0] == (1, 0) and get("task1")[0] == (0, 1)
        assert (blank[-1] - calibration("blank")) % 3 == sum(bystanders) % 3
        for donor in SOURCES:
            single = get("science", donor)
            early, joint, late = [get(mode, donor) for mode in ("pilotFirst", "joint", "scienceFirst")]
            assert single[0] == (1 - right, right)
            assert early[0] == joint[0] == late[0]
            assert early[1] == joint[1] == late[1]  # every directed count over the window
            schedule_checks += 1
            expected_inventory = (weights.get(donor, 0) + sum(bystanders)) % 3
            assert (single[-1] - calibration("blank")) % 3 == expected_inventory
            assert (early[-1] - calibration("pilot")) % 3 == expected_inventory
            assert early[-1] == joint[-1] == late[-1]
            if contact and not right:
                assert early[2] == joint[2] == [PILOT[-1], G]
                assert late[2] == [G, PILOT[-1]]
                assert early[3] == late[3] == 0
                assert all(r[4] == list(TASK) and r[1][TASK[0], G, 0] == 1
                           for r in (early, joint, late))
            mixed = tuple(joint[0][i] - single[0][i] - pilot[0][i] + blank[0][i]
                          for i in range(2))
            assert mixed == ((-1, 1) if contact and not right else (0, 0))
            result = dict(blank=blank[0], science=single[0], pilot=pilot[0],
                          both=joint[0], marginalScience=tuple(a-b for a, b in zip(joint[0], pilot[0])),
                          mixedDifference=mixed)
            label = ("open" if contact else "diverted") + ("Right" if right else "Left")
            assert table.setdefault(label, result) == result
    assert len(scores) == 384 and schedule_checks == 72
    early = scores[0, 1, 0, (0, 0), SOURCES[0], "pilotFirst"]
    late = scores[0, 1, 0, (0, 0), SOURCES[0], "scienceFirst"]
    clock = dict(
        observer=TASK[0], credits=[early[3] + 1, early[3] + 2],
        payersPilotFirst=early[2], payersScienceFirst=late[2], forkPayees=early[4],
    )
    return dict(exposures=len(scores), scheduleComparisons=schedule_checks,
                work=table, leftTaskClock=clock)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    report = run()
    text = json.dumps(report, indent=2) + "\n"
    output = HERE / "readings.json"
    if args.record:
        output.write_text(text)
    assert output.read_text() == text
    print(text)
