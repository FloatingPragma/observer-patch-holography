"""Price the genuine joint redemption and infer two unlabelled sources."""

from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SINGLE = run_path(str(HERE.parent / "single_source/read.py"))
BOND, REF = SINGLE["BOND"], SINGLE["REF"]
SITES = sorted(BOND["CREW"])
A, B, DOSE = (BOND[k] for k in ("A", "B", "DOSE"))
METERS = ((32676864, 32676871), (32674330, 32674335))


def rank(columns):
    """Exact elimination on integer rows, dividing only by common factors."""
    rows = [list(row) for row in columns]
    pivots = 0
    for j in range(len(rows[0])):
        chosen = next((i for i in range(pivots, len(rows)) if rows[i][j]), None)
        if chosen is None:
            continue
        rows[chosen], rows[pivots] = rows[pivots], rows[chosen]
        p = rows[pivots]
        for i in range(pivots + 1, len(rows)):
            row = rows[i]
            if row[j]:
                row = [p[j] * a - row[j] * b for a, b in zip(row, p, strict=True)]
                factor = gcd(*row) or 1
                rows[i] = [v // factor for v in row]
        pivots += 1
        if pivots == len(rows):
            break
    return pivots


def sparse_fit(reading, columns):
    """Every representation on zero, one or two sites, of either sign."""
    if not any(reading):
        return [{}]
    choices = []
    for site, col in columns.items():
        n = reading[5]  # each column contributes one to the pooled count
        if all(n * a == b for a, b in zip(col, reading, strict=True)):
            choices.append({site: n})
    for u, v in combinations(columns, 2):
        x, y = columns[u], columns[v]
        j = next(i for i in range(len(x)) if x[i] != y[i])
        den = x[j] - y[j]
        numer = reading[j] - reading[5] * y[j]
        other = reading[5] * den - numer
        if (
            numer
            and other
            and all(
                numer * a + other * b == den * t
                for a, b, t in zip(x, y, reading, strict=True)
            )
        ):
            choices.append({u: Fraction(numer, den), v: Fraction(other, den)})
    return choices


def witness(values):
    u, v, z = values[2:5]
    return 14639 * u - 72 * v - 440 * z


def price_ab(values):
    assert witness(values) == 0
    u, v = values[2:4]
    det = 48 * 1541 - 8 * 6
    return Fraction(1541 * u - 8 * v, det), Fraction(48 * v - 6 * u, det)


def check(key, data, reciprocal, neighbour, old, reset):
    roster = {int(u): faces for u, faces in old["roster"].items()}
    exits, _ = REF["interfaces"](roster)
    assert (
        data["start"] == reciprocal["start"] == neighbour["start"] == old["warm_survey"]
    )
    assert data["warm"] == reciprocal["warm"] == neighbour["warm"] == old["warm"]
    warm = REF["survey"](data["start"], roster)
    bonds = BOND["calibration"](reciprocal, roster, warm, exits)
    outside = SINGLE["outlets_from_drives"](roster, exits, warm, neighbour, old)
    more = BOND["drive_fields"](data, roster, warm, exits, METERS)
    columns = {}
    for u in SITES:
        entries = (
            [DOSE * h[u] for h in bonds + outside] + [1] + [DOSE * h[u] for h in more]
        )
        assert all(e.denominator == 1 for e in entries)
        columns[u] = tuple(map(int, entries))

    def read(start, final, paid):
        BOND["tickets"](roster, paid)
        _, five = SINGLE["observe"](roster, bonds, outside, start, final, paid)
        total = sum(len(bytes.fromhex(paid.get(str(u), ""))) for u in exits)
        initial, end = (REF["survey"](s, roster) for s in (start, final))
        extra = []
        for (u, v), h in zip(METERS, more, strict=True):
            words = bytes.fromhex(paid.get(str(u), ""))
            net = words.count(roster[u][0].index(v)) - words.count(
                3 + roster[u][1].index(v)
            )
            extra.append(BOND["corrected"]((u, v), h, roster, initial, end, net))
        values = (*five, total, *extra)
        assert all(t.denominator == 1 for t in values)
        return tuple(map(int, values))

    scores = {u: witness(c) for u, c in columns.items()}
    assert {u for u, s in scores.items() if s == 0} == {A, B}
    assert (
        min(s for u, s in scores.items() if u not in (A, B))
        == scores[32674335]
        == 290304
    )
    assert columns[A][2:5] == (48, 6, 1596) and columns[B][2:5] == (8, 1541, 14)
    dependencies = {}
    selections = {"old": range(6), "H": range(7), "J": (*range(6), 7), "both": range(8)}
    for name, idx in selections.items():
        dependencies[name] = [
            sites
            for sites in combinations(SITES, 4)
            if rank([[columns[u][j] for j in idx] for u in sites]) < 4
        ]
    assert len(dependencies["old"]) == 3 and not dependencies["both"]
    assert dependencies["H"] and dependencies["J"]

    def registered(trial):
        return read(data["start"], trial["final"], trial["paid"])

    def admissions(trial):
        assert all(
            cut == len(data["warm"][str(u)]) // 2 for u, cut, n in trial["admissions"]
        )
        return {u: n for u, _, n in trial["admissions"]}

    predictions = [sparse_fit(registered(trial), columns) for trial in data["pairs"]]
    for trial, pred, (i, j) in zip(
        data["pairs"], predictions, combinations(range(13), 2), strict=True
    ):
        expected = {SITES[i]: 1 + (i + 2 * j) % 5, SITES[j]: 1 + (3 * i + j) % 7}
        assert pred == [expected] and admissions(trial) == expected
    controls = {k: registered(t) for k, t in data["controls"].items()}
    assert set(controls) == {
        "four_left",
        "four_right",
        "five_left",
        "five_right",
        "centre",
        "shell",
        "AB",
        "AB_plus_neighbour",
    }
    for k, v in controls.items():
        known = admissions(data["controls"][k])
        assert v == tuple(
            sum(n * columns[u][j] for u, n in known.items()) for j in range(8)
        )
        assert sparse_fit(v, columns) == ([known] if len(known) <= 2 else [])
    for left, right in (
        ("four_left", "four_right"),
        ("five_left", "five_right"),
        ("centre", "shell"),
    ):
        assert (
            controls[left][:6] == controls[right][:6]
            and controls[left][6:] != controls[right][6:]
        )
    assert price_ab(controls["AB"]) == (1, 1)
    assert witness(controls["AB_plus_neighbour"]) == 290304

    REF["check"](old, reset)
    flight = {}
    for mode in ("flight", "local"):
        for arm in ("", "A", "B", "AB"):
            trial = old["singles"][mode + "/" + arm]
            values = read(trial["initial"], trial["final"], trial["observations"])
            assert price_ab(values) == (int("A" in arm), int("B" in arm))
            known = {{"A": A, "B": B}[s]: 1 for s in arm}
            assert sparse_fit(values, columns) == [known]
            if mode == "flight":
                flight[arm] = values
            else:
                assert flight[arm] == values
    assert flight["AB"] == controls["AB"]
    difference = tuple(x - y for x, y in zip(flight["A"], flight["B"], strict=True))
    assert difference[5] == 0 and sparse_fit(difference, columns) == [{A: 1, B: -1}]
    if key == "0/0":
        print("Joint capture:", flight["AB"], "signed difference:", difference)
        print(
            "Dependent quadruples using old, H, J, both:",
            {k: len(v) for k, v in dependencies.items()},
        )
        print(
            "Equal-count controls, new H and J values:",
            {k: v[6:] for k, v in controls.items()},
        )
    return columns


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    load = REF["load"]
    data, reciprocal, single, original, reset = [
        load(path)
        for path in (
            HERE / "books.json.gz",
            HERE.parent / "books.json.gz",
            HERE.parent / "single_source/books.json.gz",
            HERE.parents[1] / "books.json.gz",
            HERE.parents[2] / "reset.json.gz",
        )
    ]
    assert (
        set(data)
        == set(single)
        == set(reciprocal)
        == set(original)
        == {"0/0", "0/1", "1/0", "1/1"}
    )
    panels = [
        check(k, v, reciprocal[k], single[k], original[k], reset[int(k[0])])
        for k, v in data.items()
    ]
    assert all(panel == panels[0] for panel in panels)
    print(
        "All 78 pairs located and weighed in every panel. All 715 quadruples independent. Three outside collectors certify the genuine pair against arbitrary nonnegative loads on all thirteen sites."
    )


if __name__ == "__main__":
    main()
