"""Independently settle both arms and forecast the interval of differing direct marks."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "f5fa883549f9fa791e97ab65746d9fe6bf07bbf6cd4f859a5a053015ca096a90"
SWEEP = "e4e4ef5ef7394d3370e5e461cf709377859fc3fc31f5f2da97da8c9a8c247fff"
RESERVED = {0: 1, 1: 1, 2: 3, 3: 4, 5: 7, 7: 10, 13: 23, 19: 38,
            31: 69, 38: 88, 39: 89, 46: 106, 47: 111}
CHANGED = "4,1,1,0,0"


def load(name, expected):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def fingerprint(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def replay(panel, early, k, *, follow=None, peer=7, balance=None):
    # Propagate the two registrations separately over the same directed payments.
    opening = {int(u): v for u, v in panel["opening"].items()}
    roster = {int(u): v for u, v in panel["roster"].items()}
    stock = {u: a[0] for u, a in opening.items()}
    hand = {u: a[1] for u, a in opening.items()}
    credit = {u: a[2] for u, a in opening.items()}
    debit = {u: a[3] for u, a in opening.items()}
    known = {u: a[4]+a[5] for u, a in opening.items()}
    readers = {0: 0, 5: 1, 16: 2, peer: 3}
    front = {str(peer): [], "16": []}
    words = {u: bytearray() for u in opening}
    marks7 = []
    direct = []
    loss = 0
    lane = 1
    snapshots = [[], []]
    active = [set(), set()]
    groups = []

    def advance(grant=None):
        nonlocal lane, loss
        for u, n in (grant or {}).items():
            stock[u] += n
            if stock[u] > 1:
                active[u % 2].add(u)
        incoming = {}
        pay = active[lane]
        active[lane] = set()
        for u in pay:
            assert u % 2 == lane
            for _ in range(min(3, stock[u]-1)):
                op = hand[u]
                hand[u] = (op+1) % 3
                stock[u] -= 1
                debit[u] += 1
                words[u].append(op)
                v = roster[u][0][op]
                if v == panel["sink"]:
                    loss += 1
                else:
                    assert v % 2 != lane
                    incoming.setdefault(v, []).append((roster[v][1].index(u), u))
            if stock[u] > 1:
                active[lane].add(u)
        for v, entries in incoming.items():
            active[1-lane].add(v)
            for slot, u in sorted(entries):
                words[v].append(3+slot)
                credit[v] += 1
                stock[v] += 1
                known[v] = list(map(max, known[v], known[u]))
                if v in readers:
                    known[v][readers[v]] = credit[v]
                if v in (peer, 16):
                    front[str(v)].append(known[v][readers[v] ^ 1])
                if v == peer:
                    marks7.append((known[u][:2], known[v][:2]))
                    if u == 16:
                        assert known[v][2] == credit[16]
                        direct.append(credit[16])
        lane = 1-lane

    def save():
        for j in range(2):
            snapshots[j].append({str(u): [credit[u], debit[u], stock[u], known[u][2*j:2*j+2]]
                                 for u in (7, 16, 33)})

    advance({9: 7, 35: 7, 18: 7})
    advance()
    assert words[7] == bytes([5]) and not words[16]
    save()
    advance({7: 2, 33: 1+early})
    save()
    advance({} if early else {16: 1})
    save()
    grant = dict.fromkeys((0, 7, 9, 16, 18, 29, 35), 48)
    grant[33] = k + int(not early)
    # Record the numbers of issues only to check the mechanism after prediction.
    cuts = {}
    while any(active) or not groups:
        n, m = debit[33], debit[16]
        advance(grant if not groups else {})
        if not groups:
            save()
        if follow and not cuts and len(words[16]) >= follow[0]:
            assert len(words[16]) == follow[0] and words[16][-1] == 5
            cuts = {str(u): len(words[u]) for u in (7, 16, 29, 33, 52, 54)}
            if callable(follow[1]):
                return follow[1](stock, words, advance)
            if balance is not None:
                at_cut = {str(u): [stock[u], hand[u]] for u in balance}
            advance(follow[1])
            if balance is not None:
                advance()
                assert words[16][-1] == 5 and len(words[16]) == follow[0]+6
                after = {str(u): len(words[u]) for u in (16, 33, 52, 54)}
                advance({u: n-follow[1].get(u, 0) for u, n in balance.items()})
        else:
            advance({16: 1} if not groups and early else {})
        if not groups:
            save()
        groups.append((debit[33]-n, debit[16]-m))
    assert max(stock.values()) == 1
    text = {str(u): w.hex() for u, w in words.items() if w}
    row = dict(words=text, loss=loss, ordinary=snapshots[0], registered=snapshots[1], front=front)
    if follow:
        assert cuts
        row = dict(words=text, front=front, loss=loss, cuts=cuts)
        if balance is not None:
            row["before"] = row.pop("cuts")
            row.update(payment=at_cut, after=after)
    compact = dict(words=fingerprint(text), direct=direct, marks=fingerprint(front[str(peer)]), loss=loss)
    return row, compact, groups, marks7


def forecast(word, k):
    """Read only 33's Early journal from the original budget. No simulator dates."""
    assert word[:2] == bytes([0, 1])
    pos = 2
    for j in range(1, len(word)):
        while pos < len(word) and word[pos] >= 3:
            k += 1
            pos += 1
        if k < 3:
            return j
        assert word[pos:pos+3] == bytes([2, 0, 1])
        k -= 3
        pos += 3
    raise AssertionError("Insufficient prefix")


def direct_marks(arm):
    receipts = [x for x in bytes.fromhex(arm["words"]["7"]) if x >= 3]
    return [m for m, x in zip(arm["front"]["7"], receipts, strict=True) if x == 4]


def compare(panel, sweep, k, predicted=RESERVED):
    original = panel["arms"]
    if sweep:
        n = forecast(bytes.fromhex(original["early"]["words"]["33"]), k)
        assert n == predicted[k]
        expected = direct_marks(original["late"])[n]
    paid = 0
    traces = []
    for arm in ("early", "late"):
        result = replay(panel, arm == "early", k)
        row, small = result[:2]
        if sweep:
            assert small == sweep[str(k)][arm]
        else:
            assert row == original[arm]
        traces.append(result)
        paid += sum(x >= 3 for w in row["words"].values() for x in bytes.fromhex(w))
    (e, a, g, m), (l, b, h, v) = traces
    x, y = e["words"], l["words"]
    assert x.keys() == y.keys()
    assert {u for u in x if x[u] != y[u]} == {"16", "33"}
    for u in ("16", "33"):
        assert Counter(bytes.fromhex(x[u])) == Counter(bytes.fromhex(y[u]))
    assert e["loss"] == l["loss"]
    assert all(f["7"] == t["7"] for f, t in zip(e["ordinary"], l["ordinary"], strict=True))
    if sweep:
        assert g[:n-1] == h[:n-1] == [(3, 3)]*(n-1)
        assert g[n-1][0] < 3 and h[n-1] == (g[n-1][0]+1, 3)
        assert g[n-1][1] == 3 and g[n:] == h[n:]
        diffs = [p-q for p, q in zip(a["direct"], b["direct"], strict=True)]
        assert diffs == [1]*n + [0]*(len(diffs)-n)
        assert a["direct"][n] == b["direct"][n] == expected
    assert m == v  # Every delivered and retained pair of original marks at 7.
    return paid


def baseline_marks(panel, changed):
    a, b = (panel["arms"][name] for name in ("early", "late"))
    e, l = direct_marks(a), direct_marks(b)
    diff = [x-y for x, y in zip(e, l, strict=True)]
    f = [i+1 for i, (x, y) in enumerate(zip(a["front"]["7"], b["front"]["7"],
                                              strict=True)) if x != y]
    if changed:
        assert bytes.fromhex(a["words"]["16"])[:4] == bytes([3, 5, 0, 1])
        assert bytes.fromhex(b["words"]["16"])[:3] == bytes([3, 0, 1])
        assert a["front"]["7"][:4] == [82, 82, 82, 87]
        assert b["front"]["7"][:4] == [82, 82, 82, 86]
        assert diff == [1]*114+[0]*94 and f == list(range(4, 333))
        return
    assert diff == [1]*113+[0]*96 and f == list(range(3, 329))
    assert (e[:2], l[:2], e[113], l[113]) == ([83, 86], [82, 85], 414, 414)
    assert forecast(bytes.fromhex(a["words"]["33"]), 48) == 113
    assert len(bytes.fromhex(a["words"]["7"])) == 1212
    assert a["ordinary"][2]["16"][1:] == b["ordinary"][2]["16"][1:]
    assert a["ordinary"][2]["16"][1:3] == [83, 1]


def check():
    data = load("books.json.gz", DIGEST)
    extra = load("sweep.json.gz", SWEEP)
    assert set(extra) == set(data)-{CHANGED} == {"3,3,0,0,0", "4,0,1,0,1"}
    baseline = total = cases = 0
    for key, panel in data.items():
        baseline += compare(panel, None, 48)
        baseline_marks(panel, key == CHANGED)
        if key == CHANGED:
            continue
        assert set(map(int, extra[key])) == set(RESERVED)
        for k in RESERVED:
            total += compare(panel, extra[key], k)
            cases += 1
    return baseline, total, cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
