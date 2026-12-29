"""Find every question 4 and 43 can each answer from their own dated assay."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import takewhile
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE.parent / "read.py"))


def events():
    archive = source["reader"]["load"](HERE.parents[1] / "reports.json.gz")
    rows = defaultdict(dict)
    for key, _, _, _, _, before, raw in source["cases"]():
        seed, index, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        start = source["reader"]["after_source"](
            before, source["reader"]["book"](raw["early"])
        )
        r = archive[key]["before"]
        words = source["reader"]["book"](r["words"])
        work = source["first_payments"](start, words, 1, 4)
        slot = 3 + start[4]["priority"].index(1)
        paid = bytes(takewhile(lambda x: x & 7 == slot, words[4]))
        assert work["closingSlot"] == 3 and start[4]["priority"][0] == 15
        next_entry = words[4][len(paid)]
        opened = start[4]["credit"] + start[4]["debit"]
        four = (paid, next_entry, tuple(work["payeeCredits"]), tuple(work["ordinals"]))
        root = (words[43], tuple(r["receiverCredits"]))
        assert len(root[0]) + root[1][0] == root[1][1]
        assert start[43]["debit"] + root[1][0] == r["receiverVersions"][0]
        rows[arm][int(index)] = (
            four,
            root,
            (opened, opened + len(paid) + 1),
            tuple(r["receiverVersions"]),
        )
    return rows


def local_cells(readouts):
    grouped = defaultdict(int)
    for i, record in enumerate(readouts):
        grouped[record] |= 1 << i
    return sorted(grouped.values())


def recoverable_questions(cells):
    # A yes/no event can be read exactly iff it is a union of whole cells.
    unions = {0}
    for cell in cells:
        unions |= {q | cell for q in unions}
    return unions


def partition(left, right):
    left_cells, right_cells = local_cells(left), local_cells(right)
    questions = recoverable_questions(left_cells) & recoverable_questions(right_cells)
    atoms = [
        q
        for q in sorted(questions)
        if q and all(other in (q, 0) or q & other != other for other in questions)
    ]
    assert recoverable_questions(atoms) == questions
    assert sum(atoms) == (1 << 16) - 1
    return [[m for m in range(16) if a >> m & 1] for a in atoms]


def slope(cells, rare):
    """dH/dx at x=1/4 under equal weights within rare and ordinary arms.

    The log coefficients sum n/12 times log(n/4) over ordinary cells.
    """
    coefficients = [Fraction(0), Fraction(0)]
    for cell in cells:
        if set(cell) == rare:
            continue
        n = len(cell)
        numerator = n
        denominator = len(rare)
        for i, prime in enumerate((2, 3)):
            while numerator % prime == 0:
                numerator //= prime
                coefficients[i] += Fraction(n, 12)
            while denominator % prime == 0:
                denominator //= prime
                coefficients[i] -= Fraction(n, 12)
        assert numerator == denominator == 1
    return coefficients


def run():
    summary = {}
    for arm, frames in events().items():
        rows = [frames[i] for i in range(16)]
        four, root, v4, vr = zip(*rows, strict=True)
        dated = partition(four, root)
        indexed = partition(list(zip(four, v4)), list(zip(root, vr)))
        rare = set((0, 1, 4, 5))
        costs = [len(row[0][0]) - 182 for row in rows]
        assert {i for i, k in enumerate(costs) if k == 1} == rare
        assert set(costs) == {0, 1}
        for cut in (dated, indexed):
            assert sorted(rare) in cut
        if arm == "baseline":
            assert dated == indexed
            assert sorted(map(len, dated)) == [4, 12]
        else:
            assert sorted(map(len, dated)) == [4, 4, 8]
            assert sorted(map(len, indexed)) == [4] * 4
            for cell in dated:
                for i in cell:
                    # Full modular score on the maximal shared clock register
                    # is ln(2) plus ln(2) for a first paid receipt at 1901.
                    first = four[i][2][0]
                    assert first in (1899, 1901)
                    assert len(cell) * 2 ** int(first == 1901) == 8
        exponents = [slope(cut, rare) for cut in (dated, indexed)]
        assert exponents == (
            [[0, 1], [0, 1]] if arm == "baseline" else [[Fraction(2, 3), 0], [0, 0]]
        )
        summary[arm] = {
            "workAndReceiptDates": dated,
            "withLocalEntryNumbers": indexed,
            "numberOfCommonQuestions": [2 ** len(dated), 2 ** len(indexed)],
            "firstCreditsAt4": dict(Counter(r[2][0] for r in four)),
            "derivativeCoefficientsOfLn2AndLn3": [
                [str(v) for v in e] for e in exponents
            ],
        }
    assert set(summary) == {"baseline", "annulus"}
    return summary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = run()
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    artifact = HERE / "readings.json"
    if args.record:
        artifact.write_text(encoded)
    assert artifact.read_text() == encoded
    print(
        "Verified all exactly recoverable common questions on 32 matched work and clock frames."
    )
