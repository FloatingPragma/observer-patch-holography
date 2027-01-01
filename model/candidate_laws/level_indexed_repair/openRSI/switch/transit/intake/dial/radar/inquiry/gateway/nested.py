"""Test a clock based on signed words and a constant rate per observer."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "groups.py"))
S = G["S"]
P = S["D"]["P"]
IDS = P["IDS"]
STOPS = {21: (102, 104, 105), 8: (204, 206, 207)}
TRIALS = {
    "pulse": (
        6,
        "7248ea3d02a427ef5c0e6f5d89020bf0ea711b85f2b812d93100532904ad6104",
        [False, [10, 3], [0, 0, 0, 0, 0, 1, 2, 1], 19, 10, 23, 64, 186],
    ),
    "visits/books": (
        390,
        "e2506589d6a11c93ca070611bb5d0a63174f3c3aab9918c84853d9e7001e4bdc",
        [True, [21, 38], [0, 0, 0, 2, 0, 1, 0, 1], 40, 21, 5, 48, 93],
    ),
}


def load(name):
    index, digest, settings = TRIALS[name]
    raw = decompress((S["P"] / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    row = json.loads(raw)[index]
    assert row[:-2] == settings
    return row


def trial(name):
    row = load(name)
    b = tuple(map(bytes.fromhex, row[-2]))
    paid = S["D"]["routes"](row[0], b)
    # A compatible comparison for the control only. The proof uses the books.
    fixed = S["appointments"](b, paid, row[0], row[3])
    dates = G["fit"](b, paid, fixed, *G["groups"](b), 100)
    return b, paid, dates


def nested(case, word, outer, inner, outward, back, extra):
    # All notebook entries in the calls below are one-based and inclusive.
    b, paid, dates = case
    a, x, y = outer
    c, u, v = inner
    i, j = outward
    k, m = back
    A, C = IDS.index(a), IDS.index(c)
    assert a != c and x <= i < m <= y and j <= u < v <= k
    assert (j - 1, A, i - 1) in paid[C]
    assert (m - 1, C, k - 1) in paid[A]
    w = bytes(map(int, word))
    assert b[A][x - 1 : y] == b[C][u - 1 : v] == w
    assert sum(code >= 3 for code in w[1:]) == 1
    # The inner observer advances once more outside the matched subinterval.
    assert (j < extra <= u or v < extra <= k) and b[C][extra - 1] >= 3
    long = dates[A][y - 1] - dates[A][x - 1]
    short = dates[C][v - 1] - dates[C][u - 1]
    assert long > short > 0
    print(word, "observers", a, c, "control intervals", long, short)
    return a, c


def purchases(bills):
    assert set(bills) == {"8", "21"}
    slots = P["slots"](True)
    for buyer, stops in STOPS.items():
        for stop, cost, hand, sale in zip(
            stops, (1, 3, 2), (2, 1, 1), bills[str(buyer)], strict=True
        ):
            n, grants, pages = sale
            assert n == stop and grants == [0] * (3 - cost) + [1] * cost
            expected = {str(buyer): bytes((hand + i) % 3 for i in range(3)).hex()}
            for peer in P["NEAR"][IDS.index(buyer)]:
                if peer != 42:
                    expected[str(peer)] = bytes([3 + slots[peer].index(buyer)]).hex()
            assert pages == expected


def check():
    pulse = trial("pulse")
    grant = pulse[0][IDS.index(23)][:186]
    assert P["slots"](False)[23][2] == 40 and grant[-1] == 5 and grant.count(5) == 64
    # Door numbers agree, even though the inner issues go to collector 42.
    assert P["NEAR"][IDS.index(3)][2] == P["NEAR"][IDS.index(10)][1] == 42
    first = nested(pulse, "23", (10, 4, 5), (3, 3, 4), (4, 2), (7, 5), 6)
    second = nested(pulse, "14", (3, 91, 92), (10, 92, 93), (91, 89), (94, 92), 90)
    assert first == second[::-1]
    print("Opposite strict rate requirements in the same trial.")
    nested(
        trial("visits/books"),
        "4204",
        (21, 102, 105),
        (8, 204, 207),
        (103, 203),
        (208, 105),
        204,
    )
    raw = decompress((HERE / "nested.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "2c67550501fdae97241dee0f9244aa872e15fd107a45612950fcf0c50b7ec530"
    )
    purchases(json.loads(raw))
    print("Both 4204 intervals cost 1, 3, 2 at the three stops.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
