"""Keep the launch and the route. Read H last within P's intake."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "echo.py"))
R = E["R"]
DIGEST = "93fd6310c296a7157a1d52f76d29db59e0410187350f693ccdf34cdcb608fad8"


def load(name, expected):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def report_dates(lab, row, front):
    # At each P group: credit just before the issues, credit at H,
    # outer mark there and credit just before the next group.
    door = lab["near"][0].index(lab["ids"][1])
    slot = 3 + lab["priority"][0].index(lab["ids"][1])
    count = 0
    groups = []
    for symbol in bytes.fromhex(row["words"][0]):
        if symbol == door:
            if groups:
                groups[-1].append(count)
            if len(groups) == 276:
                break
            groups.append([count])
        elif symbol >= 3:
            count += 1
            if symbol == slot:
                groups[-1].extend([count, front[count - 1]])
    assert len(groups) == 276 and all(len(x) == 4 for x in groups)
    return groups


def check():
    old = load("echoes.json.gz", E["DIGEST"])
    new = load("last.json.gz", DIGEST)
    changes = Counter()
    for (lab, rows), archive, swap in zip(R["panels"]("books"), old, new, strict=True):
        h = lab["ids"][1]
        order = lab["priority"]
        alt = dict(lab, priority=[[v for v in order[0] if v != h] + [h], *order[1:]])
        assert sorted(order[0]) == sorted(alt["priority"][0]) and order[0][-1] != h
        assert len(archive) == len(swap) == 16
        for row in rows:
            if row["q"] != 342 or row["selector"] == "none":
                continue
            tag = row["selector"]
            name = tag + str(row["d"])
            tape, (main, *pairs) = swap[name]
            other = dict(row, words=[tape, *row["words"][1:]], front=main)
            R["C"]["replay"](alt, other, "", 0)
            marks, (a, b) = R["observe"](lab, row)
            r, (u, v) = R["observe"](alt, other)
            assert marks[:321] == r[:321] and (a[:320], b[:320]) == (u[:320], v[:320])
            _, _, patterns = R["predict"](r[:205], u[:172], tag)
            side = 1 if v[2] else 2
            for station, initial, last, word in zip(
                (7, 9), archive[name], pairs, patterns, strict=True
            ):
                assert E["deliver"](alt, other, station) == last
                assert last[1] == initial[1]
                first = E["observed"](lab, row, initial)
                final = E["observed"](alt, other, last)
                assert final == E["forecast"](alt, word, u[164:172], v[164:172], side)
                assert first.keys() == final.keys()
                previous = report_dates(lab, row, initial[0])
                revised = report_dates(alt, other, last[0])
                for j, (sent, duration) in first.items():
                    launch = previous[sent - 1][0]
                    assert final[j][0] == sent and revised[sent - 1][0] == launch
                    start, credit, date, end = previous[j - 1]
                    assert revised[j - 1] == [start, end, date, end]
                    assert credit - launch == duration
                    assert final[j][1] == end - launch
                    changes[duration, end - launch] += 1
    assert changes == {(4, 5): 224, (4, 6): 24, (5, 5): 704, (5, 6): 72}
    print("P receipt span at H, then at completed intake", sorted(changes.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
