"""Read future reports of 54 at 7 from the earlier k=48 complete words."""
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "relay.py"))
R = E["R"]
ROSTER = E["ROSTER"]


def trace(row, opening):
    # Work in any topological order. A receipt needs its own predecessor and
    # the matching issue. No comparison of scheduler dates occurs here.
    words = {int(u): bytes.fromhex(s) for u, s in row["all"]["words"].items()}
    incoming = defaultdict(deque)
    pending = deque(words)
    ix = Counter()
    mark = Counter({54: opening["54"][2]})
    credit = opening["7"][2]
    observations = {}
    receivers = {u: ROSTER[str(u)][1] for u in words}
    targets = {u: ROSTER[str(u)][0] for u in words}
    while pending:
        u = pending.popleft()
        i = ix[u]
        word = words[u]
        while i < len(word):
            c = word[i]
            if c < 3:
                v = targets[u][c]
                if v in words:
                    queue = incoming[u, v]
                    if not queue:
                        pending.append(v)
                    queue.append(mark[u])
            else:
                v = receivers[u][c-3]
                if not incoming[v, u]:
                    break
                value = incoming[v, u].popleft()
                mark[u] = mark[u]+1 if u == 54 else max(mark[u], value)
                if u == 7:
                    credit += 1
                    observations[credit] = mark[u]
            i += 1
        ix[u] = i
    assert all(ix[u] == len(w) for u, w in words.items()) and not any(incoming.values())
    at7 = row["journals"]["7"]["events"]
    for tick, entry in R["credits"](at7).items():
        assert observations[tick] == entry["latestForeignCredit"]
    return observations


def runs():
    previous = run_path(str(HERE.parents[2] / "read.py"))
    old = previous["load"](HERE.parents[3] / "books.json.gz", previous["T"]["DIGEST"])
    for name, panels in R["data"]().items():
        opening = old[name]["opening"]
        for early in (0, 1):
            logs = {}
            for key, row in panels[f"48/{early}"]["arms"].items():
                if R["credits"](row["journals"]["7"]["events"])[262]["latestForeignCredit"] == 148:
                    obs = trace(row, opening)
                    logs[key] = [obs[j] for j in range(262, max(obs)+1)]
            yield name, early, logs


def load(file, digest):
    raw = decompress((HERE / (file+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def compare(row, z, newer):
    """Use local issue and receipt blocks to check the route through 33 and 16."""
    at54 = E["groups"](row, 54)
    assert at54[1] == bytes([3, 4+z])
    assert at54[2] == bytes([1, 2, 0])
    assert at54[3] == bytes([3, 4]+[5]*newer)
    assert at54[4] == bytes([1, 2]+[0]*newer)
    E["contact"](row, 54, 0, 33, 2, 2)
    E["contact"](row, 33, 1, 16, 2, 3)
    E["contact"](row, 16, 2, 7, 1, 4)
    if z:
        E["contact"](row, 81, 0, 54, 2, 1)
    if newer:
        E["contact"](row, 81, 0, 54, 2, 3)
        E["contact"](row, 54, 0, 33, 2, 4)
        E["contact"](row, 33, 1, 16, 2, 5)
    else:
        assert 5 not in E["groups"](row, 33)[4]


def check():
    old = R["data"]()
    extended = load("seven", "c03e22926da59c5a48d2d7b7dd7406ccc82ce2e4a8339474c6a2bf6b2124fbd5")
    control = load("paths", "c9f25e3b4281a5735c2ad76fd204f7a4c206e72583410d38f20cf3a70ce42485")
    assert old.keys() == extended.keys() == control.keys()
    counts = Counter()
    for name, panels in old.items():
        assert panels.keys() == extended[name].keys() == control[name].keys()
        for label, panel in panels.items():
            groups = {}
            for key, row in panel["arms"].items():
                seven = row["journals"]["7"]
                if R["credits"](seven["events"])[262]["latestForeignCredit"] != 148:
                    continue
                z = int(key[-1])
                compare(row, z, 1-z)
                if not z:
                    E["contact"](row, 75, 1, 54, 1, 1)
                extra = extended[name][label][key]
                home = row["journals"]["54"]["events"]
                assert R["credits"](home)[148]["gateway"] == (7 if z else 1)
                events = seven["events"]+extra["7"]
                readings = R["credits"](events)
                answer = readings[265]
                R["identical"](groups, "before", (seven["prefix"], events[:events.index(answer)]))
                assert answer["gateway"] == 1 and answer["contact"][1] == 2
                assert [readings[i]["latestForeignCredit"] for i in range(262, 267)] == (
                    [148]*3 + [151-3*z]*2)
                counts[151-3*z] += 1
            cases = control[name][label]
            for key, row in cases.items():
                z, extra = map(int, key.split("/"))
                newer = int(not z or extra)
                compare(row, z, newer)
                E["contact"](row, 16, 2, 7, 1, 6)
                at54 = R["credits"](row["54"]["events"])
                assert at54[148]["gateway"] == (7 if z else 1)
                if newer:
                    assert at54[151]["gateway"] == 7
                at7 = R["credits"](row["7"]["events"])
                assert at7[265]["latestForeignCredit"] == 148+3*newer
                counts["controls"] += 1
            assert cases["1/1"]["7"] == cases["0/0"]["7"] != cases["1/0"]["7"]
            counts["ties"] += 1
    assert counts == {148: 60, 151: 48, "controls": 48, "ties": 12}
    return counts


def order_check():
    total = 0
    for name, e, logs in runs():
        assert len(logs) == 9
        for label, marks in logs.items():
            assert marks[:5] == [148]*3+[151-3*int(label[-1])]*2
            total += 1
    assert total == 36
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
    print("Earlier full histories", order_check())
