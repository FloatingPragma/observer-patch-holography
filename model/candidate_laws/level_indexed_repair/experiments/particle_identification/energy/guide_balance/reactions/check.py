"""Check which local reaction models the recorded recoil comparisons distinguish."""

from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy


GUIDE = Path(__file__).resolve().parents[1]
INLETS = (0, 2, 4)


def run():
    # The parent reader pairs the two endpoint records in causal order. Use its
    # donor tracing only to score predicted momentum, never to set a fork bit.
    reader = runpy.run_path(str(GUIDE / "check.py"))
    chart, follow = reader["chart"], reader["follow"]
    data = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    short = data["short"]
    ports = {int(i): port for i, port in short["ports"].items()}
    fork = {i: port["ring"] for i, port in ports.items()}
    donor_mode = {d: i for i, port in ports.items() for d in port["donors"]}
    pairs = tuple(combinations(INLETS, 2))
    stars = {i: (u, *chart(u)) for i, u in fork.items()}
    bridge = {}
    for i, j in pairs:
        assert fork[j] not in chart(fork[i])
        (bridge[i, j],) = set(chart(fork[i])) & set(chart(fork[j]))

    # Changing the length of lead 2 changes no opening at any fork or its
    # immediate neighbours. All choices outside that lead are held fixed.
    for trial in data.values():
        assert trial["ports"] == short["ports"]
        assert all(trial["leads"][str(i)] == short["leads"][str(i)] for i in (0, 4))
        assert all(set(star).isdisjoint(trial["leads"]["2"]) for star in stars.values())

    def page(row, station):
        return row["pages"].get(str(station), "")

    # Set the bit template from one short-guide solo shot per inlet. Every
    # joint, serial and long-guide comparison is held out of this calibration.
    template = {i: page(short["cases"][f"solo/{i}/0"], fork[i]) for i in INLETS}
    assert all(len(bytes.fromhex(raw)) == 4 for raw in template.values())
    mass, velocity = {0: 1, 2: 2, 4: 4}, {0: -1, 2: 0, 4: 1}
    impulse = {
        (i, j): (mass[i] - mass[j]) * (velocity[j] - velocity[i]) for i, j in pairs
    }
    assert list(impulse.values()) == [-1, -6, -2]
    differences = defaultdict(set)
    linked = defaultdict(set)
    trials = equal_receiver = positive = 0
    for setting, trial in data.items():
        receiver = trial["receiver"]
        terminal = {path[-2]: int(i) for i, path in trial["leads"].items()}
        for name, row in trial["cases"].items():
            bits = {i: page(row, fork[i]) == template[i] for i in INLETS}
            predicted = sum(impulse[i, j] for i, j in pairs if bits[i] and bits[j])
            arrivals, _ = follow(row, receiver)
            difference = sum(
                mass[donor_mode[d]]
                * (velocity[terminal[payer]] - velocity[donor_mode[d]])
                for d, payer, _, _ in arrivals
            )
            assert predicted == difference
            positive += predicted != 0
            trials += 1
            if not name.endswith("/joint"):
                continue
            head = name.rsplit("/", 1)[0]
            pair = tuple(map(int, head.split("/")[0].split(",")))
            matches = 0
            for schedule in ("ij", "ji"):
                control = trial["cases"][f"{head}/{schedule}"]
                if page(row, receiver) != page(control, receiver):
                    continue
                changed = {
                    int(h)
                    for h in row["pages"].keys() | control["pages"].keys()
                    if row["pages"].get(h) != control["pages"].get(h)
                }
                later = pair[1] if schedule == "ij" else pair[0]
                assert changed == {fork[later]}
                # All other books are equal. At this fork only the order of
                # the same issues/receipts changes, preserving stock and hand.
                assert Counter(bytes.fromhex(page(row, fork[later]))) == Counter(
                    bytes.fromhex(page(control, fork[later]))
                )
                assert sorted(d for batch in row["funding"] for d in batch) == sorted(
                    d for batch in control["funding"] for d in batch
                )
                assert row["work"] == control["work"] and len(row["work"]) == 2
                star = stars[later]
                differences[later].add(
                    tuple(tuple(page(case, h) for h in star) for case in (row, control))
                )
                linked[pair].add(later)
                matches += 1
            assert matches == 1, (setting, head)
            equal_receiver += matches
    assert dict(linked) == {(0, 2): {0, 2}, (0, 4): {4}, (2, 4): {2, 4}}
    assert all(len(differences[i]) == 1 for i in INLETS)
    assert (trials, equal_receiver, positive) == (86, 24, 24)
    print(
        "All 24 equal-receiver contrasts have one changed fork and fixed neighbour books."
    )
    print("One calibrated bit per fork and the three two-fork comparisons reproduce")
    print(
        "the unequal-mass balance on 24 joint releases, 48 serial, 12 solos and 2 blanks."
    )
    print("Common neighbours by pair:", bridge)


if __name__ == "__main__":
    run()
