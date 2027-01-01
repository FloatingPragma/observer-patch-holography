"""Can equal spendable balances still give different receipt spans?"""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
P, T, S = R["P"], R["T"], R["S"]


def trip(book, start):
    entries = {u: P["log"](book, start, u) for u in (31, 46)}
    i = P["locate"](entries[46], 0, 31, 37)
    if i is None:
        return
    a = P["locate"](entries[31], 1, 46, 37)
    j = next(
        (n for n in range(a + 1, len(entries[31])) if entries[31][n][1:3] == (0, 46)),
        None,
    )
    if j is None:
        return
    k = P["locate"](entries[46], 1, 31, entries[31][j][-1])
    assert k > i
    return entries[31][a : j + 1], entries[46][i : k + 1]


def check():
    source = T["read"](HERE.parents[4] / "source.json.gz")
    data = T["read"](HERE / "orders.json.gz")
    devices = {
        arm: R["calibrate"](source[arm], data[arm].pop("high")) for arm in R["ARMS"]
    }
    a, b = R["ARMS"]
    assert devices[a][0] == devices[b][0]
    buyers = set(source[a]["collar"]["grants"])
    for _, start, _ in devices.values():
        assert all(x[2] <= 1 for x in start.values()) and all(
            start[v][2] == 1 for v in buyers
        )
    assert all(x[2] == devices[b][1][u][2] for u, x in devices[a][1].items())
    assert {
        int(v) for v, x in devices[a][1].items() if x[3] != devices[b][1][v][3]
    } == {0, 12, 164, 19, 36, 38, 40, 42, 92, 94}
    assert set(source[b]["collar"]["grants"]) == buyers
    for panel in (data, T["read"](HERE / "transfer.json.gz")):
        assert set(panel[a]) == set(panel[b]) and len(panel[a]) == 81
        counts = Counter()
        special = 0
        for label in panel[a]:
            books = [R["unpack"](d, panel[key][label]) for key, d in devices.items()]
            left, right = [
                trip(w, d[1]) for w, d in zip(books, devices.values(), strict=True)
            ]
            if not left or not right:
                continue
            counts["both"] += 1
            if left[0] != right[0] or left[1][0] != right[1][0]:
                continue
            counts["same relay"] += 1
            delta = left[1][-1][0] - right[1][-1][0]
            counts[delta] += 1

            def groups(leg):
                return sum(not x[1] and y[1] for x, y in zip(leg, leg[1:]))

            counts["groups", groups(left[1]) - groups(right[1]), delta] += 1
            if panel is data and label == "4-11":
                special += 1
                assert left[0][0][0] == 204 and left[0][-1][0] == 206
                assert (left[1][0][0], left[1][-1][0], right[1][-1][0]) == (
                    187,
                    190,
                    189,
                )
                assert (groups(left[1]), groups(right[1])) == (3, 2)
                assert books[0][14][:128] == books[1][14][:128]
                assert (books[0][14][128], books[1][14][128]) == ((1, 31), (1, 5))
                # On the returning interval A inserts two entries in B.
                assert left[1][:-3] == right[1][:-1]
                assert left[1][-1][1:] == right[1][-1][1:]
                assert left[1][-3:] == [
                    (189, 1, 27, 37),
                    (189, 0, 71, 37),
                    (190, 1, 31, 37),
                ]
        assert special == (panel is data)
        expected = (
            {
                ("groups", 0, 0): 10,
                ("groups", 1, 1): 5,
                ("groups", 0, 1): 2,
                ("groups", 1, 0): 2,
            }
            if panel is data
            else {
                ("groups", 0, 0): 14,
                ("groups", 1, 1): 2,
                ("groups", -1, -1): 2,
                ("groups", 1, 0): 2,
            }
        )
        assert counts["both"] == 47 and counts["same relay"] == sum(expected.values())
        assert all(counts[k] == n for k, n in expected.items())
        print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
