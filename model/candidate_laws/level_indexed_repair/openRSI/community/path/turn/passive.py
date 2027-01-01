"""A branch comparison from the buyer's last partial purchases. No later grant."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
ARMS = run_path(str(HERE / "collect.py"))["ARMS"]
C = run_path(str(ARMS / "check.py"))
FILE = HERE / "passive.json.gz"


def stock(chart, delta, branch):
    v = chart["stock"].copy()
    v[1] += delta
    for i in (3, 7, 9):
        v[i] += 84
    i = 6 if branch == "C" else 8
    v[i] += 3
    v[i + 1] += 1
    return v


def charts():
    for level in (2, 202):
        yield next(
            t
            for t in C["load"]("arms" + str(level))
            if t["side"] == 2 and not t["priority_reversed"] and not t["bias"]
        )


def acquire():
    A = run_path(str(ARMS / "acquire.py"))
    rows = []
    for lab in charts():
        a, ids = A["setup"](lab["level"], 2, False, False)
        assert lab["ids"] == ids
        for delta, b in product((-1, 0, 1), "CD"):
            v = a.stock.copy()
            v[ids] = stock(lab, delta, b)
            app = replace(a, stock=v)
            row = A["run"](app, ids, "", False)
            assert row == A["run"](app, ids, "", True)
            rows.append(dict(level=lab["level"], delta=delta, branch=b, **row))
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


def replay(ch, row):
    """Reconstruct both buyers’ propagated dates for unequal opening stocks."""
    names = ch["ids"] + [ch["sink"]]
    send = [[names.index(v) for v in line] for line in ch["near"]]
    take = [[names.index(v) for v in line if v >= 0] for line in ch["priority"]]
    hand = ch["hand"][:]
    stock = row["stock"][:] + [0]
    books = [bytearray() for _ in range(10)]
    total = sum(stock) - 10
    latest = [[0, 0] for _ in range(10)]
    front = [[], []]
    turns = 0
    while stock[-1] < total:
        paid = set()
        lane = turns % 2
        for i in (i for i in range(10) if names[i] % 2 == lane):
            for _ in range(min(3, stock[i] - 1)):
                v = send[i][hand[i]]
                books[i].append(hand[i])
                hand[i] = (hand[i] + 1) % 3
                stock[i] -= 1
                stock[v] += 1
                paid.add((i, v))
        for i in (i for i in range(10) if names[i] % 2 != lane):
            for j, v in enumerate(take[i]):
                if (v, i) in paid:
                    books[i].append(3 + j)
                    for k in (0, 1):
                        latest[i][k] = max(latest[i][k], latest[v][k])
                    if i in (0, 1):
                        latest[i][i] += 1
                        front[i].append(latest[i][1 - i])
        turns += 1
        assert turns < 5000
    assert stock == [1] * 10 + [total]
    assert [b.hex() for b in books] == row["words"]
    assert front == row["front"]


def word(chart, row, role):
    def who(symbol):
        name = (chart["near"] if symbol < 3 else chart["priority"])[role][symbol % 3]
        if name == chart["sink"]:
            return "exit"
        station = "PHaAbBcCdD"[chart["ids"].index(name)]
        return ("+" if symbol >= 3 else "-") + station

    return tuple(who(c) for c in bytes.fromhex(row["words"][role]))


def reconstruct(chart, row):
    """Check the two inputs just before H's last diagnostic return."""
    delta, branch = row["delta"], row["branch"]
    v = stock(chart, delta, branch)
    assert v[:2] == [1025, 1025 + delta]
    replay(chart, dict(stock=v, **row))
    p = word(chart, row, 0)
    h = word(chart, row, 1)
    assert h[3973:3977] == ("-P", "-c", "-d", "-P")
    assert h[:3977].count("-P") == 834
    assert sum(t[0] == "+" for t in h[:3976]) == 1477
    assert v[1] - 1 + 1477 - (3976 - 1477) == 2 + delta
    bought = set("CD"[: 1 + delta])
    active = bought | {branch}
    # After the previous matched H payments to C and D, both near stations
    # pay outside and point next at H. Only the chosen leaf answers.
    for i, label in ((6, "C"), (8, "D")):
        arm = word(chart, row, i)
        leaf = word(chart, row, i + 1)
        j = [j for j, t in enumerate(arm) if t == "+H"][832]
        assert arm[j : j + 2] == ("+H", "-" + label)
        assert v[i] - 1 + sum(1 if t.startswith("+") else -1 for t in arm[:j]) == 0
        send = chart["near"][i]
        assert send[(send.index(chart["ids"][i + 1]) + 1) % 3] == chart["ids"][1]
        seq = arm[: j + 2].count("-" + label)
        index = [k for k, t in enumerate(leaf) if t == "+" + label.lower()][seq - 1]
        assert (
            v[i + 1] - 1 + sum(1 if t.startswith("+") else -1 for t in leaf[:index])
            == 0
        )
        assert (leaf[index + 1] == "-" + label.lower()) == (branch == label)
    first = 3976 + 2 + delta
    assert h[3976:first] == ("-P", "-c", "-d")[: 2 + delta]
    x = first + 1 + len(active)
    assert sorted(h[first:x]) == sorted(["+P"] + ["+" + v.lower() for v in active])
    if delta < 0:
        assert h[x : x + 3] == ("-c", "-d", "+d" if branch == "C" else "+c")
        x += 3
    elif delta == 0:
        assert h[x] == "-d"
        x += 1
    assert h[x] == "-P" and h[: x + 1].count("-P") == 835
    pos = [j for j, t in enumerate(p) if t == "+H"][834]
    credit = sum(t.startswith("+") for t in p[: pos + 1])
    prediction = 1477 + 1 + len(active) + int(delta < 0)
    assert row["front"][0][credit - 1] == prediction
    assert pos + 1 == 3961 + int(delta < 0 and chart["level"] == 2)
    if delta == 0:
        assert credit == 1469 and len(p) == 3964
    return prediction


def check():
    raw = decompress(FILE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3a3bcee8068b5053c332868432d3835ce2652219385b580d02c4afe97ef0b53c"
    )
    rows = {(r["level"], r["delta"], r["branch"]): r for r in json.loads(raw)}
    assert len(rows) == 12
    for chart in charts():
        for delta in (-1, 0, 1):
            a, b = (rows.pop((chart["level"], delta, z)) for z in "CD")
            # Pay attention to the complete records, including propagated dates.
            results = [reconstruct(chart, row) for row in (a, b)]
            assert results == [1479 + int(delta != 0), 1480]
            assert a["words"][0] == b["words"][0]
            x, y = a["front"][0], b["front"][0]
            assert x[:1468] == y[:1468] and (x == y) == (delta != 0)
            print(chart["level"], delta, results)
    assert not rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit("Enable assertions. Use --native to repeat the acquisition.")
    if sys.argv[1:]:
        data = acquire()
        if sys.argv[1:] == ["--record"]:
            with FILE.open("xb") as handle:
                handle.write(compress(data, mtime=0))
        assert decompress(FILE.read_bytes()) == data
    check()
