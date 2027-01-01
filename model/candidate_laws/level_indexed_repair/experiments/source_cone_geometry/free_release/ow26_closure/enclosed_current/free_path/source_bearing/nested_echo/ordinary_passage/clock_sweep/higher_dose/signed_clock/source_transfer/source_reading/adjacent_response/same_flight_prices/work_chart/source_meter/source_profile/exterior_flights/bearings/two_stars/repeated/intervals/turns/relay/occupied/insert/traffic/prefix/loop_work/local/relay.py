"""Check the predicted first report back at 75, local costs and both paths."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
DIGEST = "ba3f99bc0d9e8d9b8e16361e830f601e12b89e15c7dc0c0bd63a59fdabf5d999"


def contacts():
    previous = run_path(str(HERE.parents[1] / "read.py"))
    old = previous["load"](HERE.parents[2] / "books.json.gz", previous["T"]["DIGEST"])
    left, right = (x["roster"] for x in old.values())
    assert left == right
    return left


ROSTER = contacts()


def followup():
    raw = decompress((HERE / "echo.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def groups(row, site):
    return [bytes(g) for _, g in groupby(R["word"](row, site), lambda op: op < 3)]


def contact(row, u, door, v, slot, group, reply=None):
    """Match by ordinal since the common cut, using the checked contact roster."""
    def number(site, op):
        tape = R["word"](row, site)
        if reply is not None:
            tape += bytes.fromhex(reply["extra"][str(site)])
        blocks = [bytes(g) for _, g in groupby(tape, lambda c: c < 3)]
        assert blocks[group].count(op) == 1
        return sum(g.count(op) for g in blocks[:group+1])
    assert ROSTER[str(u)][0][door] == v and ROSTER[str(v)][1][slot] == u
    assert number(u, door) == number(v, slot+3)


def paths(panel, key, k, e):
    s, m, z = map(int, key.split("/"))
    row = panel["arms"][key]
    opening = panel["opening"]
    assert opening["75"] == [132, 132, 1, 2]
    assert opening["54"] == [146, 143, 4, 1]
    assert opening["48"][2:] == [2, 2] and opening["81"][2:] == [1, 2]
    assert opening["33"][2:] == [k-23-e, 1+e]
    a, b, c, d, caller, gate = (groups(row, u) for u in (48, 75, 54, 81, 16, 33))
    assert a[0] == bytes((2, 0, 1))[:1+s]
    assert b[0] == bytes([3]*(s == 2)+[4])
    t = 132 + len(b[0])
    assert b[1] == bytes((2, 0, 1))[:m+len(b[0])]
    assert d[0] == bytes((3,)) and d[1] == bytes((2, 0))[:1+z]
    via = int(len(b[1]) == 3)
    assert c[0] == bytes((1, 2, 0))
    assert c[1] == bytes([3]+[4]*via+[5]*z)
    assert c[2] == bytes((1, 2, 0))[:1+len(c[1])]
    assert gate[0] == bytes((3, 4, 5))
    assert gate[1] == bytes((2, 0, 1) if e else (1, 2, 0))
    assert gate[2] == bytes([3, 4]+[5]*(via+z > 0))
    # Available issues at 33, excluding the last retained unit.
    capacity = opening["33"][2]-1+len(gate[2])
    assert gate[3] == gate[1][:capacity]
    assert caller[3] == bytes([3, 4]+[5]*(1 in gate[3]))
    for args in ((75, 2, 48, 2, 1), (48, 2, 29, 2, 2), (29, 1, 16, 1, 3),
                 (16, 0, 29, 1, 4), (29, 0, 48, 0, 5),
                 (16, 2, 7, 1, 4), (7, 1, 16, 0, 5)):
        contact(row, *args)
    if via:
        contact(row, 75, 1, 54, 1, 1)
    if z:
        contact(row, 81, 0, 54, 2, 1)
    if via+z:
        contact(row, 54, 0, 33, 2, 2)
    if 1 in gate[3]:
        contact(row, 33, 1, 16, 2, 3)
    at75 = row["journals"]["75"]["events"]
    at54 = row["journals"]["54"]["events"]
    assert at75[len(b[0])]["clock"]["credit"] == t
    assert at54[3+len(c[1])]["clock"]["credit"] == 147+via+z
    if via:
        assert at75[len(b[0])+2]["contact"] == at54[4]["contact"]


def forecast(k, e, s, m, z, t):
    return t+6-int(s == m == 0), 247+int(e and (k == 26 or z or m+t >= 135))


def return_tick(at133, at136):
    # 75's two incoming gateways. The other observations and all bids are hidden.
    if at133 == 7:   # from 48
        return 140
    assert at133 == 1  # from 54
    return 138 if at136 == 1 else 139


def check():
    first, last = R["data"](), followup()
    counts = Counter()
    assert last.keys() == first.keys()
    for name, panels in first.items():
        for k, e in product((25, 26, 48), (0, 1)):
            panel = panels[f"{k}/{e}"]
            prior = {}
            for key, row in panel["arms"].items():
                paths(panel, key, k, e)
                counts["paths"] += 1
                if k == 48:
                    continue
                s, m, z = map(int, key.split("/"))
                book = row["journals"]["75"]
                R["identical"](prior, (s, m), book)
                start = next(x for x in book["events"] if x["kind"] == "debit")
                t = start["clock"]["credit"]
                tick, mark = forecast(k, e, s, m, z, t)
                ret = last[name][f"{k}/{e}"][key]
                contact(row, 48, 1, 75, 0, 6, ret)
                answer = ret["replies"]["75"][0]
                assert bytes.fromhex(ret["extra"]["75"])[0] == 3
                assert 1 in bytes.fromhex(ret["extra"]["48"])
                assert answer["contact"][1] == 1 and answer["kind"] == "credit"
                assert (answer["clock"]["credit"], answer["latestForeignCredit"]) == (tick, mark)
                assert answer["version"] == book["events"][-1]["version"]+1
                assert tick-book["events"][-1]["clock"]["credit"] == 1
                assert book["events"][-1]["clock"]["credit"] == t+5-(s == m == 0)
                assert R["credits"](book["events"])[tick-1]["latestForeignCredit"] == 244+e
                assert row["journals"]["16"]["events"][11+int(mark > 246+e)]["kind"] == "debit"
                assert row["journals"]["16"]["events"][13+int(mark > 246+e)]["clock"]["credit"] == mark
                # Independent decoder discovered on the returned books.
                at136 = R["pre"](row, 75, 136)
                events = R["credits"](at136[1])
                assert return_tick(events[133]["gateway"], events[136]["gateway"]) == tick
                if m == 0 and s == 1:
                    other = panel["arms"][f"0/0/{z}"]
                    assert R["pre"](other, 75, 135) == R["pre"](row, 75, 135)
                    assert R["pre"](other, 75, 136) != at136
                    assert book["events"][:6] == other["journals"]["75"]["events"][:6]
                    assert book["events"][6] == events[136]
                    counts["pairs"] += 1
                counts[tick-t, mark] += 1
    assert counts == {"paths": 216, "pairs": 16, (5, 247): 10, (5, 248): 6,
                      (6, 247): 72, (6, 248): 56}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
