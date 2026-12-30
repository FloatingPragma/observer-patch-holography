"""Read the simultaneous drives, their signed response and all controls."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOND = run_path(str(HERE.parent / "read.py"))
REF = BOND["REF"]
CREW, BONDS, DOSE = (BOND[k] for k in ("CREW", "BONDS", "DOSE"))


def currents(sent):
    return tuple(sent[u, v] - sent[v, u] for u, v in BONDS)


def check(row, parent, opening):
    roster = {int(u): faces for u, faces in opening["roster"].items()}
    outlets, _ = REF["interfaces"](roster)
    assert row["warm"] == parent["warm"] == opening["warm"]
    assert row["start"] == parent["start"] == opening["warm_survey"]
    hands = REF["survey"](row["start"], roster)
    edges = [(u, v) for u in CREW for v in roster[u][0] if v in outlets or u < v]
    assert len(edges) == 27
    comparisons = {}

    def debit_reading(trial, sources):
        expected = [[u, len(row["warm"][str(u)]) // 2, DOSE] for u in sources]
        assert trial["admissions"] == expected
        cash = {u: 1 + DOSE * (u in sources) for u in CREW}
        end, receipts = REF["clearance"](trial["paid"], hands, cash, roster, outlets)
        assert end == hands == REF["survey"](trial["final"], roster)
        assert sum(receipts.values()) == DOSE * len(sources)
        return BOND["tickets"](roster, trial["paid"])

    singles = {
        int(k): debit_reading(trial, [int(k)]) for k, trial in parent["drives"].items()
    }
    columns = []
    for a, b in BONDS:
        columns.append(
            tuple(
                x - y
                for x, y in zip(currents(singles[a]), currents(singles[b]), strict=True)
            )
        )
    assert columns == [(2324, 420), (420, 2412)]
    assert columns[0][0] * columns[1][1] - columns[1][0] * columns[0][1] == 5429088
    assert set(row["arms"]) == {"++", "+-", "-+", "--"}
    for name, trial in row["arms"].items():
        sources = [
            bond[int(sign == "-")] for bond, sign in zip(BONDS, name, strict=True)
        ]
        sent = debit_reading(trial, sources)
        assert sent == singles[sources[0]] + singles[sources[1]]
        comparisons[name] = sent

    for first, second, direction, expected in (
        ("++", "--", 1, (2744, 2832, 5576)),
        ("+-", "-+", -1, (1904, -1992, 3896)),
    ):
        left, right = comparisons[first], comparisons[second]

        def difference(u, v):
            return left[u, v] - left[v, u] - right[u, v] + right[v, u]

        p, q = (difference(*bond) for bond in BONDS)
        response = p + direction * q
        assert (p, q, response) == expected
        # A restored full turn pays one per face. Count each unoriented bond
        # once, including every incident edge at an absorbing exterior home.
        norm = sum(difference(u, v) ** 2 for u, v in edges)
        assert norm == DOSE * response
    return {name: currents(sent) for name, sent in comparisons.items()}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    comparisons = REF["load"](HERE / "books.json.gz")
    singles = REF["load"](HERE.parent / "books.json.gz")
    opening = REF["load"](HERE.parents[1] / "books.json.gz")
    variants = list(product(("0", "1"), repeat=2))
    assert set(comparisons) == {
        f"{width}/{p}/{s}" for width in (3, 5) for p, s in variants
    }
    currents_by_setting = []
    for priority, service in variants:
        arm = f"{priority}/{service}"
        narrow = comparisons["3/" + arm]
        assert comparisons["5/" + arm] == narrow
        raw = check(narrow, singles[arm], opening[arm])
        currents_by_setting.append(raw)
        if arm == "0/0":
            print("Signed currents in the four joint trials:", raw)
    assert all(result == currents_by_setting[0] for result in currents_by_setting)
    print(
        "All 32 cleared books match the single-source forecasts at all 39 directed doors."
    )
    print(
        "Joint contrasts (2744, 2832) and (1904, -1992); squared norms / 4032 = 5576 and 3896."
    )


if __name__ == "__main__":
    main()
