"""Recover prices from W alone, then test independent switches and detector linearity."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
A, B, M, W, K = (BASE[k] for k in ("A", "B", "M", "W", "K"))
PARKS = [[32676891, 32676884, 32676874], [32674325, 32674418, 32674326]]
KEYS = {"", "A", "B", "AB"}


def fluctuations(values, p):
    mean = Fraction(sum(values), len(values))
    variance = sum((x - mean) ** 2 for x in values) / len(values)
    return mean, variance, variance / ((1 - p) * mean)


def check_panel(panel, resident):
    assert panel["gates"] == PARKS and set(panel["rows"]) == KEYS
    roster = {int(k): v for k, v in panel["roster"].items()}
    initial = {int(k): v for k, v in panel["opening"].items()}
    assert set(roster) == set(initial)
    assert initial[M][0] == resident
    means = {}
    for key, row in panel["rows"].items():
        rest = BASE["read"](
            roster, initial, [BASE["DONORS"][c] for c in key], row["arrivals"]
        )
        for name, station in (("A", A), ("B", B)):
            assert len(BASE["incoming"](roster, station, row["arrivals"])) == int(
                name in key
            )
        assert not BASE["incoming"](roster, W, row["arrivals"])
        prices = {}
        assert set(row["settings"]) == {
            f"{left}{right}" for left, right in product(range(3), repeat=2)
        }
        for label, test in row["settings"].items():
            left, right = map(int, label)
            switched = BASE["read"](
                roster, rest, [PARKS[0][left], PARKS[1][right]], test["probe"]
            )
            for station, gate, switch in ((A, PARKS[0], left), (B, PARKS[1], right)):
                assert BASE["incoming"](roster, station, test["probe"]) == (
                    [gate[0]] if switch == 0 else []
                )
                if switch:
                    assert rest[gate[switch]][0] == 0 and switched[gate[switch]][0] == 1
            assert len(test["tests"]) == 3
            for price, (job, close) in enumerate(test["tests"]):
                bid = BASE["read"](roster, switched, [M] * price, job)
                BASE["read"](roster, bid, [K], close)
            prices[left, right] = BASE["payment"](roster, test)
        means[key] = prices
    readings = {}
    for key, prices in means.items():
        readings[key] = {s: means[""][s] - bill for s, bill in prices.items()}
    for s in product(range(3), repeat=2):
        a, b = (int(v == 0) for v in s)
        assert means[""][s] == 2 - resident
        assert [readings[k][s] for k in ("A", "B")] == [a, b]
        assert readings["AB"][s] == (int(a or b) if resident else a + b)
    double = readings["AB"]
    for n in (2, 3):
        menu = list(product(range(n), repeat=2))
        p = Fraction(1, n)
        assert sum(left == right == 0 for left, right in menu) == len(menu) * p**2
        for key in ("A", "B"):
            assert fluctuations([readings[key][s] for s in menu], p)[2] == 1
        q = fluctuations([double[s] for s in menu], p)[2]
        assert q == (1 - p if resident else 1)
    if not resident:
        half = Fraction(1, 2)
        assert fluctuations([double[v, v] for v in range(2)], half)[2] == 2
        assert fluctuations([double[v, 1 - v] for v in range(2)], half)[2] == 0
    return readings


def verify(data):
    assert len(data) == 2 and all(len(order) == 2 for order in data)
    for resident in (0, 1):
        left, right = (check_panel(order[resident], resident) for order in data)
        assert left == right


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(BASE["load"](HERE / "books.json.gz"))
    print(
        "W measures 1 on each single. On doubles the additive meter gives 1 at both transmissions;"
    )
    print(
        "the occupied meter gives 1/2 and 2/3. Locked and complementary switches give 2 and 0 on the additive meter."
    )
