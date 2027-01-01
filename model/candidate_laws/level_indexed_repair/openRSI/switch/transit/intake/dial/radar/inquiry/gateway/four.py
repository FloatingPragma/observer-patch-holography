"""Compare four single-credit intervals and the grant prices available at their ends."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "groups.py"))
S = Z["S"]
D = S["D"]
SHA = "3b42136acb9e054d6acec916833ef734c3aa607f92536c02b629014b8f84e585"


def sample(label, k):
    raw = decompress((S["P"] / "visits" / (label + ".json.gz")).read_bytes())
    pr, pair, h, first, u, amount, m, cut, words, _ = json.loads(raw)[k]
    if label == "one":
        assert [pr, pair, h, first, u, amount, m, cut] == [
            False,
            [10, 3],
            [0, 0, 0, 0, 0, 1, 2, 1],
            19,
            10,
            1,
            60,
            117,
        ]
    else:
        assert [pr, pair, h, first, u, amount, m, cut] == [
            True,
            [21, 38],
            [0, 0, 0, 2, 0, 1, 0, 1],
            40,
            21,
            5,
            48,
            93,
        ]
    b = tuple(map(bytes.fromhex, words))
    paid = D["routes"](pr, b)
    fixed = S["appointments"](b, paid, pr, first)
    off, key = Z["groups"](b)
    return b, paid, fixed, off, key


def matches(case, left, right, worker, entry, sponsor, source, relay, leg):
    # Inputs count notebook entries from one. The checker uses compact indices.
    b, paid, fixed, off, key = case
    a, i, j = left
    z, k, m = right
    assert (
        b[a][i - 1 : j]
        == b[z][k - 1 : m]
        == (bytes((4, 2, 3)) if j - i == 2 else bytes((3, 4)))
    )
    assert (i - 1, sponsor, source - 1) in paid[a] and (
        j - 1,
        worker,
        entry - 1,
    ) in paid[a]
    assert (leg - 1, relay[0], relay[1] - 1) in paid[z]
    r = m if leg == k else k
    assert (r - 1, worker, entry) in paid[z]
    assert b[worker][entry - 1 : entry + 1] == bytes((0, 1))
    group, x = key[off[worker] + entry - 1]
    assert key[off[worker] + entry] == (group, x + 250)
    assert fixed[relay[0]][relay[1] - 1] - fixed[sponsor][source - 1] == 500


def interval(t, which):
    u, i, j = which
    return t[u][j - 1] - t[u][i - 1]


def prices():
    raw = decompress((HERE / "prices.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    first, second = json.loads(raw)
    expected = {
        8: [(239, 2, 2), (240, 3, 0), (243, 0, 0)],
        10: [(117, 2, 2), (118, 3, 0), (119, 2, 0)],
        23: [(200, 1, 0)],
        21: [(98, 1, 0)],
    }
    for v, stops in expected.items():
        pr = v in (23, 21)
        rows = (second if pr else first)[str(v)]
        P = D["P"]
        for (n, cost, hand), (cut, bill, pages) in zip(stops, rows, strict=True):
            assert cut == n and bill == [0] * (3 - cost) + [1] * cost
            outputs = {str(v): bytes((hand + i) % 3 for i in range(3)).hex()}
            for peer in P["NEAR"][P["IDS"].index(v)]:
                if peer != 42:
                    outputs[str(peer)] = bytes(
                        [3 + P["slots"](pr)[peer].index(v)]
                    ).hex()
            assert pages == outputs


def boundary_control():
    tested = 0
    for label, pr, b, first in S["menu"]():
        if label != "visits/one":
            break
        paid = D["routes"](pr, b)
        fixed = S["appointments"](b, paid, pr, first)
        off, key = Z["groups"](b)
        Z["fit"](b, paid, fixed, off, key, 250)
        tested += 1
    assert tested == 160


def check():
    prices()
    boundary_control()
    case = sample("one", 1)
    other = sample("books", 390)
    x, y = (1, 239, 241), (5, 117, 119)
    u, v = (4, 199, 200), (2, 97, 98)
    matches(case, x, y, 6, 119, 0, 286, (4, 239), 117)
    matches(other, u, v, 3, 99, 7, 236, (1, 197), 98)
    for d in (100, 200):
        a = Z["fit"](*case, d)
        c = Z["fit"](*other, d)
        X, Y, U, V = interval(a, x), interval(a, y), interval(c, u), interval(c, v)
        assert X - Y == U + V == 250 - d and U > 0 and V > 0
        assert (X, Y, U, V) == (3002, 2752 + d, 1, 249 - d)
        print("Delay and example intervals", d, X, Y, U, V)
        if d == 100:
            # Drop the common issue spacing for just the last payment by 3
            # in that group. Keep all sponsor dates, relay dates and transfers.
            for move in (150, 300):
                alt = [row.copy() for row in a]
                alt[6][119] += move
                alt[5][118] += move
                for i, row in enumerate(alt):
                    assert all(p < q for p, q in zip(row, row[1:]))
                    assert all(row[r] - alt[w][s] == d for r, w, s in case[1][i])
                assert interval(alt, x) - interval(alt, y) == 150 - move


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
