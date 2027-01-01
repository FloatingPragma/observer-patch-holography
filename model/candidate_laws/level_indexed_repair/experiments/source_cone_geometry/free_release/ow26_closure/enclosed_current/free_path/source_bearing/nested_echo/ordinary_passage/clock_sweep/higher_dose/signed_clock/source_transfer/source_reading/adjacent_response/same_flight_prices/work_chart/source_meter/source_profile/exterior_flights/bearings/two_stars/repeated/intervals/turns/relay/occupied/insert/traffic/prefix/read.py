"""Match the delivered answer at 16 and the visible prefix at 33 on every fork."""
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "read.py"))
R = T["R"]
DIGEST = "8817068e4f138b80784615e951a4145f736cc5f875d25a56671223c69300ebdd"
MIDDLE = "bc86f0ad11ededafdfa03317b2e64483b35de4bfb358517b007cef22f1116bf3"


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def forecasts(j, x, y):
    # From the earlier section of 16's book and the budgets, before reading the return.
    last = {8: 71, 14: 86, 33: 134, 60: 205}[j]
    paid = bytes([3]+[4]*int(j == 33 or x == 1)+[5]*int(y == 1+(j == 60)))
    return paid, last, last+len(paid)


def observe(panel, row, early, j, x, y):
    paid, last, prediction = forecasts(j, x, y)
    budget = {52: 1, 54: 1+(j == 60)}
    before = 6*(j+1)+early
    replay = R["replay"](panel, early, 48, follow=(before, {52: x, 54: y}),
                         peer=33, balance=budget)[0]
    assert replay == {k: v for k, v in row.items() if k != "journal"}
    u, v = (bytes.fromhex(row["words"][s]) for s in ("16", "33"))
    cut = row["before"]["33"]
    assert u[before-1:before+6] == bytes((5, 1, 2, 0, 3, 4, 5))
    assert v[cut:row["after"]["33"]] == paid+bytes((2, 0, 1) if early else (1, 2, 0))
    # Direct payment through door 1 from each site, matched by ordinal.
    assert u[:before+1].count(1) == v[:cut+1].count(3)
    assert v[:row["after"]["33"]].count(1) == u[:before+6].count(5)
    n = sum(op >= 3 for op in u[:before])
    tick = panel["opening"]["16"][2]+n
    assert tick == 85+3*j+early
    assert row["front"]["16"][n-1:n+3] == [last, last, last, prediction]
    opening = panel["opening"]["33"]
    start = sum(opening[2:4])
    journal = row["journal"]
    assert len(journal) == 1+start+row["after"]["33"]
    assert journal[start]["clock"]["credit"] == opening[2]
    credit = opening[2]
    for i, c in enumerate(v[:row["after"]["33"]], start+1):
        op = journal[i]
        assert op["version"] == i and op["previous"] == i-1
        if c >= 3:
            credit += 1
            assert op["kind"] == "credit"
            assert op["latestForeignCredit"] == row["front"]["33"][credit-opening[2]-1]
        else:
            assert op["kind"] == "debit"
        assert op["clock"]["credit"] == credit
    assert credit == prediction
    k = start+cut
    assert all(event["latestForeignCredit"] == tick for event in journal[k+1:k+1+len(paid)])
    return paid, journal[:k+1+len(paid)]


def check():
    old = load(HERE.parent / "books.json.gz", T["DIGEST"])
    total = forecasts_checked = 0
    for fname, digest, targets in (("replies", DIGEST, (8, 14, 60)), ("middle", MIDDLE, (33,))):
        data = load(HERE / (fname+".json.gz"), digest)
        assert set(data) == set(old)
        # Earlier absolute counts elsewhere can differ. Only stocks, hands,
        # peer histories and the pair's own counters enter this registration.
        p, q = data.values()
        left, right = old.values()
        assert p == q and left["roster"] == right["roster"] and left["sink"] == right["sink"]
        assert all(left["opening"][k][:2] == right["opening"][k][:2] for k in p["opening"])
        assert all(left["opening"][k][:4] == right["opening"][k][:4] for k in ("16", "33"))
        panel = dict(left, opening={k: left["opening"][k][:5]+[marks]
                                    for k, marks in p["opening"].items()})
        assert panel["roster"]["33"] == [[52, 16, 54], [16, 52, 54]]
        assert panel["roster"]["16"] == [[29, 33, 7], [7, 29, 33]]
        for early, j in product((True, False), targets):
            prefixes, terminal = {}, set()
            for x, y in product((0, 1), range(2+(j == 60))):
                row = p["arms"][f"{int(early)}/{j}/{x}/{y}"]
                paid, prefix = observe(panel, row, early, j, x, y)
                assert prefixes.setdefault(paid, prefix) == prefix
                issues = {u: [bytes.fromhex(w).count(k) for k in range(3)]
                          for u, w in row["words"].items()}
                terminal.add((R["fingerprint"](issues), row["loss"]))
                total += sum(sum(t) for t in issues.values())-row["loss"]
                forecasts_checked += len(data)
            assert len(terminal) == 1
            a, b, c, d = map(bytes, ([3], [3, 4], [3, 5], [3, 4, 5]))
            assert prefixes[b] == prefixes[d][:-1]
            if j != 33:
                assert prefixes[a] == prefixes[b][:-1] == prefixes[c][:-1]
    assert forecasts_checked == 72
    return forecasts_checked, total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
