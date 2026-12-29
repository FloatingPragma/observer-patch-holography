"""Compare restricted-reference entropy gradients on the same sixteen measured histories."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import fsum, isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parent
ANNULUS = STOCK.parents[1]
ALL = tuple(range(16))
PAIR_MENUS = ((0, 3, 4, 5, 7, 9, 10, 11, 13, 14),
              (1, 2, 4, 5, 7, 9, 10, 11, 12, 15),
              (1, 3, 4, 5, 6, 8, 10, 11, 13, 15))
PAIR_TRANSFERS = ((4, 11), (5, 11), (10, 11))
SINGLE_MENUS = ((0, 2, 3, 4, 5, 6, 9, 10, 15),
                (1, 2, 3, 4, 5, 6, 8, 10, 15),
                (1, 2, 3, 4, 5, 6, 9, 10, 14))
SINGLE_TRANSFERS = ((4, 2), (5, 3), (10, 6))


def measurements():
    registered = run_path(str(STOCK/"parity/fresh/read.py"))
    ext = run_path(str(STOCK/"exterior/read.py"))
    load = registered["load"]
    cut = ANNULUS.parents[1]
    geo = load(cut/"books-202-1500.json.gz")
    sites = {int(h): row for h, row in geo["sites"].items()}
    inner = sorted(list(run_path(str(cut/"shared/measure.py"))["rims"](sites, geo["sink"]))[3][0])
    outer = sorted(sites.keys()-set(inner))
    cases = load(STOCK/"parity/fresh/books.json.gz")["1525"]["arms"]
    paid = run_path(str(HERE/"counter/read.py"))
    counter = paid["run"]()["rows"]
    regional, flags, report, completions, paid_width = {}, {}, set(), set(), {}
    for label, arm in cases.items():
        raw = arm["source"]
        registered["audit_source"](label, raw, sites, geo["sink"])
        grants = {}
        for h, words in raw.items():
            excess = sum(1 if (w&7)<3 else -1 for w in bytes.fromhex(words))
            if excess:
                grants[int(h)] = excess
        donor, = grants.keys() & {0, 3}
        bits = tuple(h in grants for h in (3, 9, 4, 6))
        mask = sum(1 << j for j, flag in enumerate(bits[1:]) if flag)
        ident = 2*mask + int(bits[0])
        assert label == f"{mask}/{donor}" and ident not in regional
        flags[ident] = bits
        regional[ident] = tuple(raw.get(str(h), "") for h in inner)
        completions.add((regional[ident], tuple(raw.get(str(h), "") for h in outer)))
        query = ext["books"](arm["exterior"])
        ext["check_tickets"](query, sites)
        answer, dates = ext["decode"](query, sites, arm["startCredit4"])
        assert answer == bits[2:] and dates[1] > dates[0]
        report.add((regional[ident], tuple(answer)))
        paid_width[ident] = paid["COUNTS"][counter[label]["ordinary"]["counts"]]
    assert sorted(regional) == list(ALL)
    assert len(report) == len(completions) == 16
    width = Counter(regional.values())
    assert all(paid_width[k] == width[i] for k, i in regional.items())
    return regional, flags, paid_width


def summaries(menu, flags, order):
    total = Counter(1+sum(flags[k][1:]) for k in menu)
    low_marginals = [Counter(tuple(flags[k][j] for j in cols) for k in menu)
                     for size in range(1, order+1) for cols in combinations(range(4), size)]
    return total, low_marginals


def entropies(weights, reference):
    entropy = -fsum(float(p)*log(p) for p in weights.values())
    relative = fsum(float(p)*log(p/reference[i]) for i, p in weights.items())
    cross = -fsum(float(p)*log(reference[i]) for i, p in weights.items())
    assert isclose(entropy+relative, cross, rel_tol=1e-13, abs_tol=1e-13)
    return entropy, relative, cross


def finite_differences(probs, reference, start, end, raw_ratio, fixed_ratio):
    h = Fraction(1, 65536)
    for centre in (Fraction(0), probs[start]/4):
        values = []
        for shift in (centre-h, centre, centre+h):
            current = dict(probs)
            current[start] -= shift
            current[end] += shift
            assert sum(current.values()) == 1 and min(current.values()) > 0
            values.append(entropies(current, reference))
        for column in (0, 2):
            derivative = (values[2][column]-values[0][column])/(2*h)
            if column == 2:
                expected = log(fixed_ratio)
            elif centre == 0:
                expected = log(raw_ratio)
            else:
                expected = log((probs[start]-centre)/(probs[end]+centre))
            assert isclose(derivative, expected, abs_tol=2e-8)


def check_family(menus, moves, order, regional, flags, paid, expected):
    # Keep the original working-home funding distribution. The donor is always one grant.
    assert all(len(set(m)) == len(m) == len(menus[0]) for m in menus)
    assert all(summaries(m, flags, order) == summaries(menus[0], flags, order) for m in menus)
    if order == 1:
        assert all(flags[i][0] == flags[j][0] and sum(flags[i][1:]) == sum(flags[j][1:])
                   for i, j in moves)
    full = Counter(regional.values())
    reference = {i: Fraction(n, 16) for i, n in full.items()}
    matrix = []
    for menu in menus:
        restricted = Counter(regional[k] for k in menu)
        probs = {i: Fraction(n, len(menu)) for i, n in restricted.items()}
        row = []
        fixed = []
        for start, end in moves:
            assert start in menu and end in menu
            i, j = regional[start], regional[end]
            assert i != j
            ratio = probs[i] / probs[j]
            cross_ratio = reference[i] / reference[j]
            assert cross_ratio == Fraction(paid[start], paid[end])
            finite_differences(probs, reference, i, j, ratio, cross_ratio)
            assert ratio in (1, 2)
            row.append(int(ratio == 2))
            fixed.append(cross_ratio)
        assert fixed == [3, 2, 2]
        matrix.append(tuple(row))
    assert tuple(matrix) == expected
    (a,b,c), (d,e,f), (g,h,i) = matrix
    determinant = a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)
    assert abs(determinant) == 1
    print(f"{len(menus[0])}-setting menus: gradients in log(2) units {matrix}, determinant {determinant}.")
    print("Full-reference cross-entropy gradients are log(3), log(2), log(2) on every menu.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    regional, flags, paid = measurements()
    check_family(PAIR_MENUS, PAIR_TRANSFERS, 2, regional, flags, paid,
                 ((1,1,1), (0,1,0), (1,0,0)))
    check_family(SINGLE_MENUS, SINGLE_TRANSFERS, 1, regional, flags, paid,
                 ((1,1,0), (1,0,0), (0,1,1)))
