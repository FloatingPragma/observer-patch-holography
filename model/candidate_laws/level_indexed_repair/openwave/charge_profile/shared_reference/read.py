"""Blindly read both differences, then test the frozen enrollments on the books."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE, FIRST, SECOND, RECEIVER = 8, 0, 16, 5
WEIGHTS = {"A": (4, 4, 1), "B": (2, 5, 2)}
TRIPLES = tuple(product(range(3), repeat=3))


def check_books(books, doors, priority):
    sent, received = Counter(), Counter()
    for key, raw in books.items():
        site = int(key)
        for byte in bytes.fromhex(raw):
            assert 0 <= byte < 6  # unlabelled preparation
            if byte < 3:
                sent[site, doors[site][byte]] += 1
            else:
                received[priority[site][byte - 3], site] += 1
    assert sent == received
    return sent


def read_window(window, sample, marker, before, doors, priority):
    books = window["books"]
    contacts = check_books(books, doors, priority)
    assert window["marks"] == [before, before + 5]
    for site, count in ((REFERENCE, 1), (sample, 1), (marker, 3)):
        assert {v: contacts[site, v] for v in doors[site]} == dict.fromkeys(
            doors[site], count
        )
    words = bytes.fromhex(books[str(RECEIVER)])
    senders = [priority[RECEIVER][b - 3] for b in words]
    assert Counter(senders) == {REFERENCE: 1, sample: 1, marker: 3}

    def preceding(site):
        return senders[: senders.index(site)].count(marker)

    return preceding(sample) - preceding(REFERENCE)


def decode(panel):
    doors, priority = panel["doors"], panel["priority"]
    assert set(doors[RECEIVER]) == {REFERENCE, FIRST, SECOND}
    output = {}
    for triple in TRIPLES:
        ref, first, second = triple
        row = panel["cases"]["".join(map(str, triple))]
        sent = check_books(row["prep"], doors, priority)
        for site, slot in zip((REFERENCE, FIRST, SECOND), triple, strict=True):
            assert sum(sent[site, v] for v in doors[site]) == -slot % 3
        start = len(bytes.fromhex(row["prep"].get(str(RECEIVER), "")))
        d1 = read_window(row["first"], FIRST, SECOND, start, doors, priority)
        assert d1 == first - ref
        for extra, branch in enumerate(row["second"]):
            turns = check_books(branch["turn"], doors, priority)
            assert (
                sum(turns.values())
                == sum(turns[REFERENCE, v] for v in doors[REFERENCE])
                == extra
            )
            mark = start + 5 + turns[REFERENCE, RECEIVER]
            d2 = read_window(branch["scan"], SECOND, FIRST, mark, doors, priority)
            new_ref = (ref - extra) % 3
            assert d2 == second - new_ref
            output[ref, first, second, new_ref] = d1, d2
    assert len(output) == 81
    return output


def count_differences(table, weights, renewed):
    joint = Counter()
    for r, s, t in TRIPLES:
        for r2 in range(3) if renewed else (r,):
            multiplicity = weights[r] * weights[s] * weights[t]
            if renewed:
                multiplicity *= weights[r2]
            joint[table[r, s, t, r2]] += multiplicity
    return joint


def conditional_row(joint):
    counts = {d: joint[2, d] for d in (0, 1, 2)}
    total = sum(weight for (d1, _), weight in joint.items() if d1 == 2)
    assert total > 0
    return [str(Fraction(x, total)) for x in counts.values()]


def analyze():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    ordinary = decode(data["ordinary"])
    assert ordinary == decode(data["reversed"])
    result = {}
    for name, weights in WEIGHTS.items():
        held = count_differences(ordinary, weights, False)
        renewed = count_differences(ordinary, weights, True)
        single = Counter()
        for r, s in product(range(3), repeat=2):
            first, _ = ordinary[r, s, 0, r]
            single[first] += weights[r] * weights[s]
        one = [single[d] for d in range(-2, 3)]
        assert one == [4, 20, 33, 20, 4]
        first_counts = Counter()
        for (first, _), count in held.items():
            first_counts[first] += count
        assert [first_counts[d] for d in range(-2, 3)] == [
            n * sum(weights) for n in one
        ]
        assert all(
            renewed[x, y] == one[x + 2] * one[y + 2]
            for x, y in product(range(-2, 3), repeat=2)
        )
        assert conditional_row(held) == [str(Fraction(w, 9)) for w in weights]
        result[name] = dict(
            one=one,
            selected=sum(n for (d, _), n in held.items() if d == 2),
            total=sum(held.values()),
            retained=conditional_row(held),
            renewedZero=str(
                Fraction(
                    renewed[2, 0], sum(n for (d, _), n in renewed.items() if d == 2)
                )
            ),
        )

    # Two populations with identical full pair tables, including the third
    # site used as the timing marker during the first comparison.
    def slot(label):
        return 0 if label < 4 else 1 if label < 8 else 2

    controls = []
    for offset in (1, 5):
        roster = [
            (slot(r), slot(s), slot((r + s + offset) % 9))
            for r, s in product(range(9), repeat=2)
        ]
        for i, j in combinations(range(3), 2):
            pairs = Counter((v[i], v[j]) for v in roster)
            assert all(
                pairs[r, s] == WEIGHTS["A"][r] * WEIGHTS["A"][s]
                for r, s in product(range(3), repeat=2)
            )
        counts = Counter(ordinary[r, s, t, r] for r, s, t in roster)
        controls.append(conditional_row(counts))
    assert controls == [["1", "0", "0"], ["0", "1", "0"]]
    result["pairwiseMatchedControls"] = controls
    return result


def frame(label, observer, clock, substrate, reading, values):
    return dict(
        label=label,
        observer=observer,
        clock=clock,
        substrate=substrate,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(result):
    a, b = result["A"], result["B"]
    return dict(
        id="shared-reference",
        title="Which residents give the same difference?",
        rows=["OW-01", "OW-09"],
        preparation="A whole Level 0 sphere. Three separately funded neighbours of observer 5 each return one receipt per complete turn.",
        scope="Relative resident readings on the paid clock. The two source enrollments are supplied. Charge and neutral-particle identification need a calibrated electric difference on the same products.",
        frames=[
            frame(
                "Compare two residents",
                "Observer 5",
                "Count the pilot receipts before each science receipt between two funding marks.",
                "8 and 0 each make one payment per round. 16 makes a full turn as a timing marker.",
                "Two source enrollments give identical counts at all five signed differences.",
                [
                    ("Differences", "−2, −1, 0, +1, +2"),
                    ("Counts out of 81", ", ".join(map(str, a["one"]))),
                ],
            ),
            frame(
                "Keep the reference for a second comparison",
                "Observer 5",
                "A second marked window contains three new pilot receipts.",
                "Keep 8 in place. The former pilot, 16, becomes the second sample. Select the first comparison’s maximum difference.",
                "5 distinguishes the two enrollments with the second reading. Repreparing 8 independently removes that distinction.",
                [
                    ("Second difference zero, A", a["retained"][0]),
                    ("Second difference zero, B", b["retained"][0]),
                    ("New reference, either source", a["renewedZero"]),
                ],
            ),
            frame(
                "Hold every two-source calibration fixed",
                "Observer 5",
                "Use the same two measured windows with the reference retained.",
                "Enroll two correlated sources with exactly the same ordered pair counts on all three pairs.",
                "The selected second difference is always zero in one enrollment and always one in the other. Pairwise calibration alone cannot establish the population of an independently sampled third source.",
                [
                    ("Zero in first control", result["pairwiseMatchedControls"][0][0]),
                    ("Zero in second control", result["pairwiseMatchedControls"][1][0]),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = analyze()
    for name, contents in (("readings.json", result), ("replay.json", replay(result))):
        dest = HERE / name
        raw = json.dumps(contents, indent=2) + "\n"
        if args.record:
            with dest.open("x") as stream:
                stream.write(raw)
        assert dest.read_text() == raw
    print(result)
