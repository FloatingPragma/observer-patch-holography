"""Only P's earlier H stamps enter the price forecast. Replay after prediction."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "purchase" / "read.py"))
C = M["C"]
R = run_path(str(HERE.parent / "read.py"))
BOOKS = "206271a4e37f9dd005559eae2e48bdcfd10b63b0624b12767d7c2aeb41e10f12"
PRICES = "61ec3fc88491d82e6509765956342022412bc06d93aabba68c4a7bea2f9f4d60"


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def stamps(word, column, door):
    answer = [None]
    credits = iter(column)
    for k in word:
        if k >= 3:
            mark = next(credits)
            if k == door:
                answer.append(mark)
                if len(answer) == 197:
                    return answer
    raise AssertionError("Incomplete P record")


def orientation(word, b):
    # The three issues of each P purchase are contiguous. Read only the
    # arrivals between the third and fourth purchases. B has no reserve.
    groups = 0
    present = False
    for x in word:
        if x < 3:
            groups += 1
            if groups == 10:
                return 1 if present else 2
        elif groups == 9 and x == b:
            present = True
    raise AssertionError("Missing B calibration window")


def forecast(r, side):
    assert len(r) == 197
    start = 213 + (1 if side == 1 else 4) - 32
    return [r[i + 4] - r[i] - 6 for i in range(start, start + 8)]


def score(lab, row, tests):
    C["replay"](lab, row, "", 64)
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in line] for line in lab["near"]]
    take = [[ids.index(v) for v in line if v >= 0] for line in lab["priority"]]
    stock = row["stock"] + [0]
    hand = lab["hand"][:]
    assert len(tests) == 8
    result = []
    for j in range(1, 221):
        for lane in (0, 1):
            for u, i in enumerate(ids[:10]):
                if i % 2 != lane:
                    continue
                n = min(3, stock[u] - 1)
                if u < 2:
                    assert n == 3
                for _ in range(n):
                    stock[send[u][hand[u]]] += 1
                    stock[u] -= 1
                    hand[u] = (hand[u] + 1) % 3
        if j < 213:
            continue
        copies = tests[j - 213]
        assert copies.keys() == {"", "near", "outer"}
        end = {k: M["replay"](send, take, stock, hand, k, v) for k, v in copies.items()}
        assert end["near"] == end["outer"]
        assert copies["outer"]["fresh"] - copies["near"]["fresh"] == 2
        result.append(copies[""]["fresh"] - copies["outer"]["fresh"])
    return result


def check():
    errors = Counter()
    old = archive(HERE.parent / "books.json.gz", BOOKS)
    new = archive(HERE / "prices.json.gz", PRICES)
    for case, rows in zip(old, new, strict=True):
        lab = next(
            x
            for x in C["load"]("arms" + str(case["level"]))
            if x["side"] == case["side"]
            and not x["priority_reversed"]
            and not x["bias"]
        )
        assert lab["ids"] == case["ids"]
        assert set(rows) == {s + str(d) for s in ("C", "D") for d in range(-3, 5)}
        door = 3 + lab["priority"][0].index(case["ids"][1])
        for row in case["rows"]:
            if row["q"] != 342 or row["selector"] == "none":
                continue
            r = stamps(bytes.fromhex(row["words"][0]), row["front"][0], door)
            slot = 3 + lab["priority"][0].index(case["ids"][4])
            side = orientation(bytes.fromhex(row["words"][0]), slot)
            expected = forecast(r, side)
            reversed_side = forecast(r, 3 - side)
            assert side == case["side"]
            # A second calculation. Forecast from the same two words
            # which predict the dates of echoes at P.
            marks, (a, b) = R["observe"](lab, row)
            event, count, patterns = R["predict"](marks[:205], a[:172], row["selector"])
            assert event == 149 and side == (1 if b[2] else 2)
            step = 1 if side == 1 else 4
            assert expected == [
                sum(sum(w[i : i + 4]) for w in patterns) - 2
                for i in range(step, step + 8)
            ]
            label = row["selector"] + str(row["d"])
            actual = score(lab, row, rows[label])
            assert actual == expected
            assert Counter(reversed_side) == Counter(actual)
            # Enrollment enters only as a check of the aggregate after scoring.
            offset = row["d"] + (3 if row["selector"] == "C" else -3)
            agreement = M["SOURCE"]["M"][offset % 8]
            assert agreement == count
            assert Counter(actual) == Counter(
                {0: agreement // 2, 1: 8 - agreement, 2: agreement // 2}
            )
            assert sum(actual) == 8 and sum((w - 1) ** 2 for w in actual) == agreement
            errors[sum(a != b for a, b in zip(actual, reversed_side, strict=True))] += 1
    assert errors == {0: 8, 2: 8, 4: 48}
    return 8 * sum(errors.values()), sum(i * n for i, n in errors.items())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
