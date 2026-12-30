"""Verify the travelling signatures and independently read the bills at those stations."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
BUYERS = (64157, 62751, 62737)
PAIRS = ((0, 1), (1, 2), (0, 2))


def load(file):
    return json.loads(gzip.decompress(file.read_bytes()))


def prices(row):
    idx = [row["roster"].index(u) for u in BUYERS]
    cols = row["columns"]
    result = {}
    for n in (96, 192):
        diff = [
            [
                sum(cols[f"{u}/{n}"]["issues"][i]) - sum(cols["None/0"]["issues"][i])
                for i in idx
            ]
            for u in BUYERS
        ]
        nums = [diff[i][i] + diff[j][j] - diff[i][j] - diff[j][i] for i, j in PAIRS]
        result[n] = nums
    return result


def check_prefixes(row):
    for key, cut in row["cuts"].items():
        v, arm, delay, rev = key.split("/")
        v, delay, rev = int(v), int(delay), int(rev)
        paths = P["RIG"][{0: "PATHS", 2: "TRAIN", 4: "LONG_TRAIN"}[v]]
        ids, _, _ = P["RIG"]["layout"](202, paths)
        src = load(
            HERE.parent
            / {0: "wider.json.gz", 2: "train.json.gz", 4: "long_train.json.gz"}[v]
        )
        entry = src[f"202/44/{rev}/{delay}"][arm]
        assert entry["early"] == cut["early"]
        decoded = P["books"](202, entry, paths)
        for i, (station, p) in enumerate(zip(BUYERS, P["STATIONS"], strict=True)):
            assert ids[p] == station
            u = str(station)
            ticks = 9 if not v else 11
            stop = P["closed_prefix"](decoded[p], ticks)
            assert stop == cut["sizes"][u] and len(cut["books"][u]) == 2 * stop
            assert entry["books"][u][: 2 * stop] == cut["books"][u]
            assert (
                P["readings"](decoded[p][:stop])
                == P["forecast"](v, arm, i, delay)[:ticks]
            )


def check_journals(r, raw):
    assert raw["prefix"] == r["cuts"]["0/both/0/0"]
    assert set(raw["surveys"]) == set(r["columns"])
    total = 0
    for key, panel in raw["surveys"].items():
        paid, received = {}, {}
        assert sorted(map(int, panel)) == r["roster"]
        for i, u in enumerate(r["roster"]):
            h = panel[str(u)]
            doors = r["doors"][str(u)]
            assert sorted(doors) == sorted(h["payers"])
            word = bytes.fromhex(h["book"])
            total += len(word)
            pre = raw["prefix"]["books"].get(str(u))
            if pre:
                assert word.hex().startswith(pre) and 2 * h["purchaseAfter"] >= len(pre)
            assert (
                h["purchaseAfter"] == raw["surveys"]["None/0"][str(u)]["purchaseAfter"]
            )
            common = raw["surveys"]["None/0"][str(u)]["book"]
            assert (
                h["book"][: 2 * h["purchaseAfter"]] == common[: 2 * h["purchaseAfter"]]
            )
            counts = [0, 0, 0]
            for w in word:
                label, op = divmod(w, 8)
                assert op < 6
                if op < 3:
                    counts[op] += 1
                    paid.setdefault((u, doors[op]), []).append(label)
                else:
                    received.setdefault((h["payers"][op - 3], u), []).append(label)
            assert counts == r["columns"][key]["issues"][i]
        for u in BUYERS:
            for v in r["doors"][str(u)]:
                for e in ((u, v), (v, u)):
                    assert paid.get(e, []) == received.get(e, [])
    return total


def audit():
    rows = {r: load(HERE / f"r{r}.json.gz") for r in (47, 51, 96, 150, 220)}
    for r, row in rows.items():
        assert row["radius"] == r
        check_prefixes(row)
        assert row["cuts"]["0/both/0/0"] == rows[47]["cuts"]["0/both/0/0"]
    large = rows[150]
    assert set(large["cuts"]) == {
        "0/blank/0/0",
        "0/left/0/0",
        "0/right/0/0",
        "0/both/0/0",
        "0/both/1/1",
        "0/swapped/1/1",
        "2/both/0/0",
        "4/both/1/1",
    }
    assert rows[150]["columns"] == rows[220]["columns"]
    assert all(
        c["artificial"] == 0 and c["lastShell"] == 126
        for c in large["columns"].values()
    )
    assert all(c["artificial"] > 0 for c in rows[96]["columns"].values())
    bill = prices(large)
    assert bill == {96: [377, 377, 482], 192: [753, 756, 974]}
    a, b, c = (F(n, 576) for n in bill[192])
    gram = 4 * a * b - (a + b - c) ** 2
    projection = gram / (4 * (2 * a + 2 * b - c))
    assert gram > 0 and projection == F(1990847, 4709376)
    tickets = check_journals(large, load(HERE / "local_books.json.gz"))
    return {r: prices(row) for r, row in rows.items()}, tickets, projection


if __name__ == "__main__":
    assert __debug__
    for key, value in zip(
        ("prices", "local entries", "equal projected step squared"), audit()
    ):
        print(key, value)
