"""Compare every tagged ticket and the two independently witnessed recoil contrasts."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "check.py"))
relay = run_path(str(HERE.parents[1] / "relay.py"))
guide = run_path(str(HERE.parents[2] / "check.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def encode(tag, marks):
    assert 0 <= tag < 8
    result = 0
    for i, mark in enumerate(marks):
        if tag & (1 << i):
            result |= mark
    return result


def quadratic(long, short):
    return long * long - long * short + short * short


def assay(banks, trial, marks, chart, choices_to_test):
    for choices in choices_to_test:
        source = dict(zip((0, 2, 4), choices, strict=True))
        responses = {}
        for setting, first, last_serial, payer, witness in [
            ("long", (0, 2), "ji", 1896, 1873),
            ("short", (0, 4), "ij", 1960, 2025),
        ]:
            data = banks[setting]["cases"]
            tickets = []
            for (i, j), schedule in ((first, "ij"), ((2, 4), last_serial)):
                stub = f"{i},{j}/{source[i]}{source[j]}/"
                joint, serial = data[stub + "joint"], data[stub + schedule]
                assert joint["pages"]["1841"] == serial["pages"]["1841"]
                assert joint["work"] == serial["work"]
                received = []
                for key in (stub + "joint", stub + schedule):
                    arrivals, _ = guide["follow"](data[key], 1841)
                    received.append({donor: inlet for donor, inlet, _, _ in arrivals})
                    tickets.append(
                        prior["first_tag"](trial[setting][key], chart, payer, witness)
                    )
                joint_ends, serial_ends = received
                assert joint_ends.keys() == serial_ends.keys() and len(joint_ends) == 2
                assert set(joint_ends.values()) == set(serial_ends.values())
                assert all(joint_ends[u] != serial_ends[u] for u in joint_ends)
            p, q, r, s = tickets
            assert (
                p == r and q == marks[0] and s == marks[2 if setting == "long" else 1]
            )
            responses[setting] = [
                ((p >> i) & 1) - ((q >> i) & 1) - ((r >> i) & 1) + ((s >> i) & 1)
                for i in range(5)
            ]
        values = [
            quadratic(long_value, short_value)
            for long_value, short_value in zip(
                responses["long"], responses["short"], strict=True
            )
        ]
        # Squared bit-vector norm equals half the sum of squared Euclidean gate separations.
        # In the Boolean cube, the squared Euclidean distance counts unequal bits.
        a, b, c = marks
        assert (
            sum(values) * 2
            == (a ^ b).bit_count() + (a ^ c).bit_count() + (b ^ c).bit_count()
        )
        yield values[0], sum(values)


def check_pages(banks, old, trial, marks, chart):
    total = 0
    for side, runs in trial.items():
        for case, pages in runs.items():
            raw = banks[side]["cases"][case]["pages"]
            baseline = old["cases"][side]["gates"][case]
            assert pages.keys() == raw.keys() == baseline.keys()
            for u, word in pages.items():
                assert relay["strip"](word) == raw[u]
                assert bytes.fromhex(word) == bytes(
                    w % 8 + 8 * encode(w // 8, marks)
                    for w in bytes.fromhex(baseline[u])
                )
            relay["tape_graph"](pages, chart)
            total += 1
    return total


def pentad(banks, old, chart):
    records = load(HERE / "pentad.json.gz")
    labels = (1, 2, 3, 5, 7)
    edges = list(combinations(labels, 2))
    triangles = list(combinations(labels, 3))
    assert set(map(tuple, records["gateBits"].values())) == set(triangles)
    matrix = []
    for key, marks in records["gateBits"].items():
        trial = {side: settings[key] for side, settings in records["cases"].items()}
        assert check_pages(banks, old, trial, marks, chart) == 8
        assert len(list(assay(banks, trial, marks, chart, [(0, 0, 0)]))) == 1
        matrix.append([Fraction(i in marks and j in marks) for i, j in edges])
    # Exact rank of the observed triangle-to-edge map. Each row sums to three.
    # It is nonsingular, so a common row sum value has only the constant-edge solution.
    for j in range(len(edges)):
        pivot = next(i for i in range(j, len(matrix)) if matrix[i][j])
        matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
        pivot_value = matrix[j][j]
        matrix[j] = [v / pivot_value for v in matrix[j]]
        for i, row in enumerate(matrix):
            if i != j:
                matrix[i] = [
                    a - row[j] * b for a, b in zip(row, matrix[j], strict=True)
                ]
    assert matrix == [[int(i == j) for j in range(10)] for i in range(10)]
    print("All ten observed triangle sums determine all ten squared edge lengths.")


def main():
    guide_path = HERE.parents[2]
    banks = load(guide_path / "books.json.gz")
    chart = json.loads((guide_path / "aperture.json").read_text())
    old = load(HERE.parents[1] / "relay-books.json.gz")
    held = load(HERE / "books.json.gz")
    expected = {
        "blank": (0, 0),
        "gates": (1, 3),
        "rotated": (1, 3),
        "nested": (0, 2),
        "separated": (1, 5),
    }
    assert set(held["gateBits"]) == {"nested", "separated"}
    counted = Counter()
    for book in (old, held):
        for name, marks in book["gateBits"].items():
            trial = {side: records[name] for side, records in book["cases"].items()}
            assert len(set(marks)) == (1 if name == "blank" else 3)
            assert all(
                trial[side].keys() == banks[side]["cases"].keys() for side in trial
            )
            counted[name] += check_pages(banks, old, trial, marks, chart)
            assert set(
                assay(banks, trial, marks, chart, product(range(2), repeat=3))
            ) == {expected[name]}
            assert counted[name] == 86
            print(
                name,
                "first-bit / five-bit squared spreads",
                expected[name],
                "; all 8 donor triples",
            )
    assert set(counted) == expected.keys()
    pentad(banks, old, chart)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
