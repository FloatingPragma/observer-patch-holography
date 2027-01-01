"""Read X's two echoes, including registered marks. Check an issue-based dating."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "863599ed5cfc864214892c55b4a6e2600a367040e2c4b1b97fdd548ef891414a"


def read(row):
    """Name each original by its ordered endpoints and directed occurrence."""
    sites = row["sites"]
    x, p, *arms = sites
    assert row["stock"] == [4, 6] + [1] * len(arms)
    delivered, paid = {}, {}
    books = {}
    for i, u in enumerate(sites):
        book = []
        balance = row["stock"][i]
        ready = row["ready"][i]
        mask = int(row["tag"] and u == arms[-1])
        credits = 0
        counts = Counter()
        for byte in bytes.fromhex(row["words"][i]):
            label, d = divmod(byte, 8)
            if d < 3:
                assert ready == d and mask == label and balance > 1
                ready = (d + 1) % 3
                balance -= 1
                v = row["doors"][i][d]
                if v != row["sink"]:
                    counts[u, v] += 1
                    paid[u, v, counts[u, v]] = credits, label
                book.append(("out", v, credits, d))
            else:
                v = row["priority"][i][d - 3]
                counts[v, u] += 1
                credits += 1
                delivered[v, u, counts[v, u]] = credits, label
                mask |= label
                balance += 1
                book.append(("in", v, credits, d))
        assert balance == 1
        books[u] = book
    assert delivered.keys() == paid.keys()
    assert all(delivered[k][1] == paid[k][1] for k in paid)
    assert [d for _, _, _, d in books[x]] == [3, 2, 0, 1, 3, 2, 0, 3, 1]
    assert [paid[x, p, j][0] for j in (1, 2)] == [1, 2]
    assert [delivered[p, x, j][0] for j in (1, 2, 3)] == [1, 2, 3]
    marks = [paid[p, x, j][0] for j in (1, 2, 3)]
    assert marks == [0, 1, 2 + int(len(arms) == 2 or row["late"])]
    differences = [marks[j] - delivered[x, p, j][0] for j in (1, 2)]
    assert differences[0] == 0 and differences[1] in (0, 1)
    j = row["x_journal"]
    assert len(j) == 10 and j[0]["kind"] == "opening"
    for i, (item, (kind, _, t, _)) in enumerate(zip(j[1:], books[x], strict=True), 1):
        assert item["version"] == i and item["clock"]["credit"] == t
        assert item["kind"] == ("credit" if kind == "in" else "debit")
    if x == row["bea"] and p == 0:
        assert [z["latestForeignCredit"] for z in j if z["kind"] == "credit"] == marks
    dates(row, books, differences[1])
    return differences[1]


def dates(row, books, extra):
    """One construction on every local entry. Times in sixteenths."""
    sites = row["sites"]
    x, p, *arms = sites
    rank = {v: i for i, v in enumerate(row["priority"][1]) if v >= 0}
    offset = {v: 8 + 4 * ((rank[v] > rank[x]) - (rank[v] < rank[x])) for v in rank}
    # P uses its own contact counts and inlet order. For outgoing issues
    # choose the first allowed date strictly after the last dated entry.
    occasions = Counter()
    issued = {}
    received = {}
    t = 0
    for kind, v, _, d in books[p]:
        if kind == "out":
            delay = 3 - (d - row["ready"][1]) % 3
            t = ((t + delay) // 16 + 1) * 16 - delay
            if v in rank:
                occasions[v] += 1
                issued[p, v, occasions[v]] = (t, delay)
        else:
            u = 16 * occasions[v] + offset[v]
            assert u > t
            t = u
            occasions[v, p] += 1
            received[v, p, occasions[v, p]] = t
    # Each leaf knows its door position at P. Only P's last door can
    # miss the third delivery, resuming in the next unit interval.
    for v in rank:
        last = (row["doors"][1].index(v) - row["ready"][1]) % 3 == 2
        previous = n = 0
        for kind, u, j, _ in books[v]:
            if kind == "in":
                t = 16 * (j + int(j == 3 and last))
                received[p, v, j] = t
            elif u == p:
                n += 1
                t = 16 * j + offset[v] - 2
                issued[v, p, n] = (t, 2)
            else:
                t = previous + 1
            assert t > previous
            previous = t
    assert set(issued) == set(received)
    # A strictly increasing change on all dates preserves every order.
    # Neither end of any working flight straddles the break at 44.
    for stretch in (0, 2):

        def change(t):
            return t + stretch * (t > 44)

        for key, (issue, delay) in issued.items():
            assert change(received[key]) == change(issue) + delay
        assert [change(received[p, x, j]) for j in range(1, 4)] == [
            16,
            32,
            48 + stretch,
        ]
        assert [change(received[x, p, j]) for j in (1, 2)] == [24, 40]
        for j in (1, 2):
            call = change(received[x, p, j])
            issue = change(issued[p, x, j + 1][0])
            last = max(
                change(t)
                for (_, v, _), t in received.items()
                if v == p and change(t) < issue
            )
            assert issue - call == 5 + (j - 1) * stretch
            assert last - call == 4 * (j - 1) * extra
            cost = (
                change(received[x, p, j])
                - change(received[p, x, j])
                + change(received[p, x, j + 1])
                - last
            )
            assert cost == 16 + (j - 1) * (stretch - 4 * extra)
            if stretch:
                assert abs(cost - 16) == (j - 1) * 2


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert len(rows) == 24
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        assert all(
            a[k] == b[k]
            for k in ("sites", "stock", "priority", "tag", "doors", "reverse", "level")
        )
        assert a["ready"][:2] == b["ready"][:2] and not a["late"] and b["late"]
        x, p, *arms = a["sites"]
        before, after = read(a), read(b)
        same = a["x_journal"] == b["x_journal"]
        if len(arms) == 2:
            assert (before, after) == ((1, 0) if a["reverse"] else (0, 1))
            assert a["x_marks"] == b["x_marks"] == [3, 3]
            assert same != a["tag"]
            if a["tag"]:
                assert a["x_journal"][:8] == b["x_journal"][:8]
                assert [z["x_journal"][8]["packetLabels"] for z in (a, b)] == [0, 1]
        else:
            assert (before, after) == (0, int(not a["reverse"]))
            assert same == (x != a["bea"])
            if p != 0:
                assert a["x_marks"] == b["x_marks"] == [0, 0]
        print(
            a["sites"],
            "reverse",
            a["reverse"],
            "tag",
            a["tag"],
            "same X journal",
            same,
            "extra ticks",
            before,
            after,
        )


if __name__ == "__main__":
    main()
