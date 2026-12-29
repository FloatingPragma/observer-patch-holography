"""Bound stationary clock rates from every ordered pair of receipt dates."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LEDGER = run_path(str(HERE.parent / "read.py"))
PAIR = (124, 101)


def interval(local, pair, payers=(None, None), cap=(None, None)):
    past = LEDGER["end_ancestors"](local)
    clocks = [
        [
            (h, t)
            for t in local.get(h, ())
            if t[1] == h and (payer is None or t[0] == payer)
        ][:n]
        for h, payer, n in zip(pair, payers, cap, strict=True)
    ]
    after, before = [], []
    for i, a in enumerate(clocks[0], 1):
        for j, b in enumerate(clocks[1], 1):
            if a in past[b]:
                after.append((i, j))
            if b in past[a]:
                before.append((i, j))
    lower, upper = Fraction(0), None
    lower_witness = upper_witness = None
    for (i, j), (k, prior_b) in product(after, before):
        if j == prior_b:
            assert i < k
            continue
        bound = Fraction(i - k, j - prior_b)
        if j > prior_b and bound > lower:
            lower, lower_witness = bound, (i, j, k, prior_b)
        if j < prior_b and (upper is None or bound < upper):
            upper, upper_witness = bound, (i, j, k, prior_b)
    if upper is None or lower < upper:
        q = lower + 1 if upper is None else (lower + upper) / 2
        left = max((i - q * j for i, j in after), default=None)
        right = min((k - q * prior_b for k, prior_b in before), default=None)
        assert left is None or right is None or left < right
        delta = (
            (left + right) / 2
            if left is not None and right is not None
            else (
                left + 1 if left is not None else right - 1 if right is not None else 0
            )
        )
        assert all(i < delta + q * j for i, j in after)
        assert all(delta + q * j < i for i, j in before)
    return lower, upper, lower_witness, upper_witness


def read_panel(filename, pair):
    data = json.loads(gzip.decompress((HERE / filename).read_bytes()))
    roster = data["roster"]
    measured = {}
    for case, row in data["rows"].items():
        prices = []
        for k in ("before", "after"):
            result = []
            for h in data["sources"]:
                offers = row[k][str(h)]
                assert not any(offers[:-1])
                loc, _, sent = LEDGER["ordered_tickets"](offers[-1], roster)
                assert len(sent) == 1 and next(iter(sent))[0] == h and len(loc) == 2
                result.append(len(offers) - 1)
            prices.append(result)
        arm = case.split("/")[0]
        assert (
            prices[0] == prices[1] == {"B": [1, 2], "C": [2, 1], "blank": [2, 2]}[arm]
        )
        local, _, sent = LEDGER["ordered_tickets"](row["words"], roster)
        vacant = [
            h for h, price in zip(data["sources"], prices[0], strict=True) if price == 2
        ]
        assert not any(ticket[1] in vacant for ticket in sent)
        if row["firstFill"] is not None:
            _, _, with_fill = LEDGER["ordered_tickets"](row["firstFill"], roster)
            assert set(sent) < set(with_fill) and any(
                ticket[1] in vacant for ticket in with_fill
            )
        measured[case] = local
    def dated_books(arm, setting):
        row = data["rows"][f"{arm}/{setting}"]
        return row["start"], [row["words"].get(str(h), "") for h in pair]

    for key in measured:
        arm, setting = key.split("/", 1)
        if arm == "blank":
            blank = dated_books(arm, setting)
            assert dated_books("C", setting) == blank
            assert dated_books("B", setting) != blank
    return measured


def fmt(bounds):
    lo, hi = bounds[:2]
    if hi is not None and lo >= hi:
        return "no constant ratio"
    return f"({lo},{hi if hi is not None else 'infinity'})"


def main():
    F = Fraction
    all_cases = "--all" in sys.argv[1:]
    for filename, pair in (
        ("books.json.gz", PAIR),
        ("references.json.gz", PAIR),
        ("shell.json.gz", (20, 23)),
    ):
        panel = read_panel(filename, pair)
        result = {}
        matched = {}
        payers = {}
        for setting in sorted({key.split("/", 1)[1] for key in panel}):
            shots = {arm: panel[arm + "/" + setting] for arm in ("B", "C", "blank")}
            common = [
                min(sum(t[1] == h for t in book[h]) for book in shots.values())
                for h in pair
            ]
            for arm, local in shots.items():
                key = arm + "/" + setting
                result[key] = interval(local, pair)
                matched[key] = interval(local, pair, cap=common)
                refs = ()
                if filename == "references.json.gz":
                    ref_homes = tuple(int(v) for v in setting.split("/")[0].split("+"))
                    refs = interval(local, pair, payers=ref_homes)
                    payers[key] = refs
                if all_cases or setting in ("24+6", "127+102/6+12"):
                    print(
                        pair,
                        key,
                        fmt(result[key]),
                        "matched",
                        common,
                        fmt(matched[key]),
                        "reference",
                        fmt(refs) if refs else "off",
                    )
            assert result["C/" + setting][:2] == result["blank/" + setting][:2]
        if filename == "books.json.gz":
            assert result["B/24+6"] == (F(4, 5), F(1), (5, 6, 1, 1), (1, 2, 8, 9))
            assert result["C/24+6"] == (F(1), F(5, 4), (2, 2, 1, 1), (2, 2, 7, 6))
            assert matched["B/24+6"][:2] == (F(4, 5), F(5, 4))
            assert result["B/12+12"][:2] == (1, 1)
            for arm, expected in (
                ("B", ((1, 1), (1, 1))),
                ("C", ((2, 1), (1, 2))),
                ("blank", ((2, 1), (1, 2))),
            ):
                first = tuple(
                    LEDGER["transfers"](panel[arm + "/24+6"], a, b, []).credit_periods[
                        0
                    ]
                    for a, b in (pair, pair[::-1])
                )
                assert first == expected
        elif filename == "references.json.gz":
            assert result["C/127+102/12+6"][:2] == (F(7, 6), F(3, 2))
            assert result["B/127+102/6+12"][:2] == (F(6, 7), F(1))
            assert payers["B/127+102/6+12"][:2] == (F(3, 5), F(4, 3))
            assert payers["C/127+102/6+12"][:2] == (F(1, 3), F(3))
            assert result["B/115+10/12+12"][:2] == (F(3, 4), F(3, 2))
        else:
            assert result["B/24+6"][:2] == (F(1), F(7, 6))
            assert result["B/6+24"][:2] == (F(9, 10), F(10, 9))
            assert result["C/24+6"][:2] == (F(1), None)
    print(
        "All 66 exposures checked. Each clock pair distinguishes B from blank. "
        "C and blank give identical dated books in all 22 settings."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--all"]):
        raise SystemExit("Use assertions. --all prints every exposure.")
    main()
