"""Test a positive source scalar and the labelled source contrast against Z’s held echo."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE.parent / "read.py"))
G = run_path(str(HERE.parents[1] / "relay_geometry/read.py"))
GET = H["J"]["load"]


def measured(case, geometry, panel, name):
    bits, date, cost, bill, words = H["read_specimen"](name, case["report"], panel)
    key, mode = name.split()
    previous = geometry["cases"][key][mode]
    assert case["ticket"] == previous["ticket"] and case["prefix"] == previous["at20"]
    assert case["survey"] == {
        **previous["survey"],
        "columns": {"96": previous["survey"]["columns"]["96"]},
    }
    cut = case["survey"]
    chart = geometry["roster"]
    marks = geometry["landmarks"]

    def read(book):
        return G["SURVEY"]["compare_books"](book, cut["local"], chart, marks)

    blank = read(cut["empty"])
    cols = {}
    for h in marks:
        bought = read(cut["columns"]["96"][str(h)])
        cols[h] = {u: bought[u] - blank[u] for u in marks}
    ds = tuple(
        cols[a][a] + cols[b][b] - cols[a][b] - cols[b][a]
        for a, b in combinations(marks, 2)
    )
    assert ds == (197, 190, 198, 288, 310, 286)
    z, door = marks[:2]
    echo = G["echoes"](cut["columns"]["96"][str(z)], chart, z, door)[5]
    return bits, date, cost, bill, words, echo


def normalized(counts, n):
    return {k: F(v, n) for k, v in counts.items() if v}


def main():
    data = GET(HERE / "books.json.gz")
    source = GET(HERE.parent / "books.json.gz")
    old = source["windows"]["ordinary 97-120"]
    driver = data["driver"]
    assert all(driver[k] == old[k] for k in ("driver", "start", "end"))
    seq, end = H["SOURCE"]["settings"](
        driver["driver"], source["w"], source["peer"], source["roster"], driver["start"]
    )
    assert list(end) == driver["end"]
    slots = [
        (j, (a, b))
        for j, (a, b) in enumerate(pairwise(seq))
        if a[0] != b[0] and a[1] != b[1]
    ]
    assert {str(j) for j, _ in slots} == set(data["paths"]) and len(slots) == 8
    panel = GET(H["JOBS"] / "jobs.json.gz")["5"]
    geometry = GET(HERE.parents[1] / "relay_geometry/books.json.gz")["5"]
    readings = {
        k: measured(case, geometry, panel, k) for k, case in data["specimens"].items()
    }
    by_arm = defaultdict(list)
    patterns = {
        "direct": ((0, 0), (1, 1)),
        "crossed": ((0, 1), (1, 0)),
        "product": tuple(product(range(2), repeat=2)),
    }
    for j, words in slots:
        for arm, selectors in patterns.items():
            expected = []
            for left, right in selectors:
                a = words[left][0] + words[right][1]
                b = words[1 - left][0] + words[1 - right][1]
                for mode in ("EE", "LL"):
                    name = f"{a}/{b} {mode}"
                    by_arm[arm, mode].append(readings[name])
                    expected.append(name)
            assert data["paths"][str(j)][arm] == expected
    signs = {}
    moments = {}
    product_law = None
    budgets = {}
    preps = {}
    for arm in ("product", "direct", "crossed"):
        for mode in ("EE", "LL"):
            cases = by_arm[arm, mode]
            n = len(cases)
            joint = Counter()
            dates = Counter()
            echoes = Counter()
            bills = Counter()
            journals = Counter()
            payments = 0
            for bits, date, cost, bill, words, echo in cases:
                joint[bits] += 1
                dates[date] += 1
                echoes[echo] += 1
                bills.update(bill)
                journals.update(words)
                payments += cost
            assert normalized(bills, n) == budgets.setdefault(
                mode, normalized(bills, n)
            )
            assert normalized(journals, n) == preps.setdefault(
                mode, normalized(journals, n)
            )
            if mode == "LL":
                assert joint == {(0, 0): n} and dates == {20: n} and payments == 29 * n
                assert len(echoes) == 1
                continue
            law = tuple(F(joint[a, b], n) for a, b in product(range(2), repeat=2))
            t = law[0] + law[3]
            target = {"direct": F(7, 8), "crossed": F(1, 8), "product": F(1, 2)}[arm]
            assert t == target and law == H["paired_law"](t)
            if arm == "product":
                product_law = law
                assert product_law == (F(1, 4),) * 4
            assert (
                F(dates[20] + dates[22], n) == t
                and sum(k * v for k, v in dates.items()) == 21 * n
            )
            assert payments == 47 * n
            # Every selected probability is an integer multiple of 1/16.
            # Its exponentiated mutual information has an exact rational check.
            exp16 = F(1)
            for value, q in zip(law, product_law, strict=True):
                assert (16 * value).denominator == 1
                if value:
                    exp16 *= (value / q) ** int(16 * value)
            assert exp16 == (1 if arm == "product" else F(7**7, 4**8) ** 2)
            mutual = H["kl"](law, product_law)
            assert isclose(
                mutual,
                log(2) + float(t) * log(t) + (1 - float(t)) * log(1 - t),
                abs_tol=1e-14,
            )
            signs[arm] = mutual
            expected = {1: F(1, 2), 3: t / 2, 4: (1 - t) / 2}
            assert normalized(echoes, n) == expected
            mean = sum(k * p for k, p in expected.items())
            corr = sum(
                law[2 * a + b] * (2 * a - 1) * (2 * b - 1)
                for a, b in product(range(2), repeat=2)
            )
            assert corr == 2 * t - 1 and mean == (5 - t) / 2 == F(9, 4) - corr / 4
            moments[arm] = (mean, expected)
            print(
                arm,
                n,
                "actual writer outcomes",
                list(joint[k] for k in product(range(2), repeat=2)),
                "I nats",
                round(mutual, 9),
                "mean sixth Z echo",
                mean,
            )
    assert (
        signs["product"] == 0
        and isclose(signs["direct"], signs["crossed"], abs_tol=1e-14)
        and signs["direct"] > 0
    )
    d, a = moments["direct"]
    c, b = moments["crossed"]
    tv = sum(abs(a[k] - b[k]) for k in a) / 2
    assert (d, c, tv, (c - d) / 2) == (F(33, 16), F(39, 16), F(3, 8), F(3, 16))
    print(
        "Direct vs crossed: sixth-echo TV",
        tv,
        "minimum worst-case scalar-only mean error",
        (c - d) / 2,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
