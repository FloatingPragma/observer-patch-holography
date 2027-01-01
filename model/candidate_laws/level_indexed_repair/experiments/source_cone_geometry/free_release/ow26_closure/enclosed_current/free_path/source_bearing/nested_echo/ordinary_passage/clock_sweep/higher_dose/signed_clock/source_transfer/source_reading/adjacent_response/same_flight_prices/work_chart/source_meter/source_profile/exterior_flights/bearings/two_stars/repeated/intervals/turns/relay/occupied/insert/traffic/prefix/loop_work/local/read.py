"""Read a price at 16 before predicting the next payer and the contact at 7."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "713c9e38e0e68efe1c73476ff99656b3ba821ae0aa8e366bad5c40410797b126"


def data():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def credits(events):
    return {v["clock"]["credit"]: v for v in events if v["kind"] == "credit"}


def price(first, last):
    """Only the two reports already at 16, and the known three-job requirement."""
    return 3 - (last["latestForeignCredit"] - first["latestForeignCredit"])


def predict(first, last, bid, bypass, scarce):
    h = int(bid >= price(first, last)) + bypass
    payer = 7 if scarce and h == 0 else 33
    return payer, (146, 148, 149)[h]


def word(row, u):
    return bytes.fromhex(row["words"][str(u)])


def pre(row, u, tick):
    book = row["journals"][str(u)]
    events = book["events"]
    i = next(i for i, t in enumerate(events)
             if t["kind"] == "credit" and t["clock"]["credit"] == tick)
    return book["prefix"], events[:i+1]


def identical(table, key, value):
    assert table.setdefault(key, value) == value


def check():
    count = Counter()
    original = data()
    assert set(original) == {"3,3,0,0,0", "4,0,1,0,1"}
    left, right = original.values()
    assert left == right
    counts = Counter()
    for row in left["25/1"]["arms"].values():
        seen = credits(row["journals"]["16"]["events"])
        counts[seen[247]["latestForeignCredit"], seen[248]["gateway"]] += 1
    assert counts == {(133, 7): 4, (133, 1): 8, (134, 7): 1, (134, 1): 5}
    for groups in original.values():
        for k, e in product((25, 26, 48), (0, 1)):
            panel = groups[f"{k}/{e}"]
            arms = panel["arms"]
            prior = {}
            for s, m, z in product(range(3), range(3), range(2)):
                row = arms[f"{s}/{m}/{z}"]
                seen = row["journals"]
                caller, target = (seen[u]["events"] for u in ("16", "7"))
                i = 246+e
                early = pre(row, 16, i)
                c = credits(early[1])
                f, t = c[i-1], c[i]
                scarce = k == 25 and e == 1
                payer, mark = predict(f, t, m, z, scarce)
                assert f["latestForeignCredit"] == 132
                assert t["latestForeignCredit"] == 133 + (s == 2)
                identical(prior, ("16", s == 2), early)
                identical(prior, ("7",), pre(row, 7, 261))
                identical(prior, ("7", mark), pre(row, 7, 262))
                booked = credits(caller)[i+1]
                op = len(early[1])
                assert word(row, 16)[op-2:op] == bytes((3, 4))
                if payer == 7:
                    assert word(row, 16)[op:op+4] == bytes((1, 2, 0, 3))
                    assert booked == caller[op+3]
                else:
                    assert word(row, 16)[op] == 5 and booked == caller[op]
                trace = credits(target)
                assert [trace[j]["latestForeignCredit"] for j in range(259, 264)] == [
                    146, 146, 146, mark, mark]
                assert word(row, 7)[12:15] == bytes((3, 4, 5))
                count["cases"] += 1
                count["changed"] += payer == 7
                count["hidden"] += predict(f, t, m, 0, scarce)[0] != payer
                count[mark] += 1
    assert count == {"cases": 216, 148: 108, 146: 60, 149: 48, "changed": 10, "hidden": 10}
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
