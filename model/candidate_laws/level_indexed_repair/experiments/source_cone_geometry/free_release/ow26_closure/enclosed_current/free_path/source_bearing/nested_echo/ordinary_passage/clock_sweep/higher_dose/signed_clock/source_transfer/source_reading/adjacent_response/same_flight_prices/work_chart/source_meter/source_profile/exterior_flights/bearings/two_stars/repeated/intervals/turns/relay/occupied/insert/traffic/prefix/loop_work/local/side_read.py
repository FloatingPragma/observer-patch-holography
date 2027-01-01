"""Read two independent choices from the contact and credit on the same answer."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "relay.py"))
DIGEST = "1b3b435ca110e2a886e88254255ec7f87b5bd21c70bf1f6b8bac717c0fa7e2c6"


def read():
    raw = decompress((HERE / "side.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def decode(answer):
    assert answer["kind"] == "credit" and answer["gateway"] == 7
    assert answer["contact"][1:] == [1, 60]
    return answer["clock"]["credit"]-139, answer["latestForeignCredit"]-247


def check():
    first, side, returns = E["R"]["data"](), read(), E["followup"]()
    assert first.keys() == side.keys()
    counts = Counter()
    for name, choices in side.items():
        before = first[name]["25/1"]["arms"]
        groups = {}
        for (s, m), z in product(((0, 0), (0, 1), (1, 1), (2, 1)), range(2)):
            key = f"{s}/{m}/{z}"
            baseline = before[key]
            old = returns[name]["25/1"][key]
            book = baseline["journals"]["75"]
            start = next(t for t in book["events"] if t["kind"] == "debit")
            t = start["clock"]["credit"]
            end, value = E["forecast"](25, 1, s, m, z, t)
            for n in range(3):
                row = choices[key][str(n)]
                events = row["events"]["75"]
                ref = old["replies"]["75"][0]
                inserted = int(m and n >= 2-(s > 0))
                credit = E["R"]["credits"](events)
                answer = credit[end+inserted]
                assert answer["contact"] == ref["contact"] and answer["gateway"] == 7
                assert answer["latestForeignCredit"] == value
                assert answer["clock"]["credit"]-t == (6+inserted if m else 5)
                if n == 0:
                    assert events == book["events"]+old["replies"]["75"]
                assert row["events"]["16"] == (baseline["journals"]["16"]["events"]
                                               + old["replies"]["16"])
                sends = E["groups"](row, 104)
                assert sends[0] == bytes([2]) and sends[2] == bytes([0]) + bytes([1])*m
                assert sends[4] == (bytes([1, 2, 0])[:1+n] if m == 0 else
                                    bytes([2, 0, 1])[:1+n+(s > 0)])
                if inserted:
                    new = credit[end]
                    assert new["gateway"] == 0 and new["latestForeignCredit"] == 245
                    i = events.index(new)
                    assert events[:i] == book["events"][:i]
                    E["contact"](row, 104, 1, 75, 2, 4)
                    counts["added"] += 1
                else:
                    assert events[:events.index(answer)] == book["events"]
                if m and s < 2:
                    assert events[:events.index(credit[138])+1] == book["events"][:11]
                    head = (book["prefix"], events[:events.index(credit[138])+1])
                    E["R"]["identical"](groups, "prior", head)
                    if n == 1:
                        assert decode(answer) == (s, z)
                        counts["decoded"] += 1
                    else:
                        E["R"]["identical"](groups, (n, z), events[:events.index(answer)+1])
                counts["total"] += 1
    assert counts == {"total": 48, "added": 20, "decoded": 8}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
