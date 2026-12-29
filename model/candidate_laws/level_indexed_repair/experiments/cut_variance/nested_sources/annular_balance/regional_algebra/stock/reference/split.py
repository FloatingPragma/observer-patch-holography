"""Test whether donor entropy slopes average when a bystander's measured flag is disclosed."""
from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

STOCK = Path(__file__).resolve().parent.parent
ANNULUS = STOCK.parents[1]
BYSTANDERS = (9, 4, 6)
MASKS = tuple(range(8))


def widths(region, masks):
    counts = [Counter(region[m, d] for m in masks) for d in (0, 3)]
    assert not counts[0].keys() & counts[1].keys()
    return [sorted(c.values()) for c in counts]


def slope(region, masks):
    """exp(8*dS/dp), where p is the probability of donor 3 and masks are equiprobable."""
    first, second = widths(region, masks)
    n = len(masks)
    assert 8 % n == 0
    def weighted_product(row):
        return prod(d**d for d in row)
    return Fraction(weighted_product(first), weighted_product(second))**(8//n)


def inside_report():
    # This reader checks both ends of the native payment and the ordered marker receipts at 4.
    rows = run_path(str(STOCK/"inside/read.py"))["run"](ANNULUS)
    labels = ("0/0", "4/0", "0/3", "4/3")
    for label, payee, issue, close in zip(labels, (3, 3, 7, 3), (1919, 1919, 1919, 1920),
                                        (1901, 1902, 1901, 1902)):
        masked = rows[label]["enabled"]
        ext = rows[label]["jointAfterInside"]
        assert (masked["issuePayee"], masked["issueCredit"], masked["reportPayer"],
                masked["reportCredit"]) == (payee, issue, 5, issue+1)
        assert ext["markerCreditsAt4"] == [1900, close]
    assert rows["0/0"]["enabled"] == rows["4/0"]["enabled"]
    # The two local answers distinguish all 16 trials. Verify the averaging identity
    # for every indicator of these pairs, hence for any detector on these pairs.
    answers = {}
    for key, row in rows.items():
        m, donor = map(int, key.split("/"))
        pair = row["jointAfterInside"]
        assert pair["answerAt4"][1] == bool(m & 4)
        answers[m, donor] = (tuple(pair["answerAt0"]), tuple(pair["answerAt4"]))
    assert len(set(answers.values())) == 16
    for mark in answers.values():
        def response(masks):
            return Fraction(sum((answers[m, 3] == mark) - (answers[m, 0] == mark)
                                for m in masks), len(masks))
        assert 2*response(MASKS) == response(range(4)) + response(range(4, 8))


def main():
    exterior = run_path(str(STOCK/"exterior/read.py"))
    load = exterior["load"]
    lab = ANNULUS.parents[1]
    geo = load(lab/"books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    cuts = list(run_path(str(lab/"shared/measure.py"))["rims"](sites, geo["sink"]))
    enroll = run_path(str(STOCK/"witnesses.py"))["enroll"]
    net = run_path(str(STOCK/"read.py"))["net"]
    comparisons = informative = zero_parts = distinct = 0
    for opening, cases in enroll(load):
        originals = {}
        for label, (raw, report, start) in cases.items():
            funding = {int(h): net(w) for h, w in raw.items() if net(w)}
            donor, = funding.keys() & {0, 3}
            assert set(funding.values()) == {1}
            mask = sum(1 << j for j, h in enumerate(BYSTANDERS) if h in funding)
            assert label == f"{mask}/{donor}" and len(funding) == 1+mask.bit_count()
            words = exterior["books"](report)
            exterior["check_tickets"](words, sites)
            answer, dates = exterior["decode"](words, sites, start)
            assert answer == (bool(mask & 2), bool(mask & 4)) and dates[1] > dates[0]
            originals[mask, donor] = {int(h): w for h, w in raw.items() if w}
        assert len(originals) == 16
        for depth in (3, 4, 5):
            group = {k: tuple(books.get(h, "") for h in sorted(cuts[depth][0]))
                     for k, books in originals.items()}
            full = slope(group, MASKS)
            assert all(slope(group, [m]) == 1 for m in MASKS)
            distinct += full != 1
            for j, home in enumerate(BYSTANDERS):
                menus = [tuple(m for m in MASKS if int(bool(m & (1 << j))) == flag)
                         for flag in (0, 1)]
                left, right = (slope(group, masks) for masks in menus)
                comparisons += 1
                if full**2 != left*right:
                    informative += 1
                    zero_parts += left == right == 1
                    print(f"{opening} cut {depth} split on {home}: exp(8s) = {full}, {left}, {right}")
                if (opening, depth, home) == (1502, 3, 6):
                    assert widths(group, MASKS) == [[4, 4], [2, 2, 2, 2]]
                    assert all(widths(group, m) == [[2, 2], [2, 2]] for m in menus)
                    assert (full, left, right) == (256, 1, 1)
    assert (comparisons, informative, zero_parts, distinct) == (180, 13, 11, 9)
    inside_report()
    print("13 of 180 single-flag splits differ from the pooled slope; 11 have two zero conditional slopes.")
    print("9 of 60 pooled slopes differ from the eight fixed-background slopes. Joint 0/4 records replayed.")


if __name__ == "__main__":
    main()
