"""Compare 16's three reports of 75 with the interval recorded by 29."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "39769704b9c4e9dbc0125a01b96e4c0767225699bf99e7737d482ce8df0f2ab5"


ARCHIVES = {
    "contacts": DIGEST,
    "direct": "35b852c8d30e3addb76ff83c9d219f5d5f09f4435231129bca3e366d73eb3118",
    "cross": "f1677f5ecb8828bcc2b672a3691d390344fc07c10e7b71b3c40b2b036616ba57",
}


def load(label="contacts"):
    raw = decompress((HERE / (label+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == ARCHIVES[label]
    return json.loads(raw)


def select(events, kind, door, number):
    gateway = door if kind == "debit" else 1-door
    entry, = [t for t in events if t["kind"] == kind and t["gateway"] == gateway
              and t["contact"][1:] == [door, number]]
    return entry


def reports(events):
    return {j: select(events, "credit", 1, j)["latestForeignCredit"] for j in range(87, 96)}


def predict(a, b, c):
    r = 239 + (a >= 136)
    zero = (a == 136 and b == 141) or (b == 140 and c == 146)
    return r, int(not zero)


def dates(row, e):
    """The two matching contacts determine the wait without reading a funding label."""
    at16 = row["16/29"]["events"]
    at29 = row["29/29"]["events"]
    via75 = row["16/75"]["events"]
    start = select(at16, "debit", 0, 86)
    finish = select(at16, "credit", 1, 92)
    assert start["clock"]["credit"] == 256+e and finish["clock"]["credit"] == 258+e
    assert [t["contact"] for t in at16] == [t["contact"] for t in via75]
    arrival = select(at29, "credit", 0, 86)
    answer = select(at29, "debit", 1, 92)
    assert start["contact"] == arrival["contact"] and answer["contact"] == finish["contact"]
    assert start["peer"] == answer["owner"] and answer["peer"] == start["owner"]
    assert arrival["latestForeignCredit"] == start["clock"]["credit"]
    for j in range(87, 96):
        issue = select(at29, "debit", 1, j)
        received = select(at16, "credit", 1, j)
        assert issue["contact"] == received["contact"]
        assert received["clock"]["credit"] == 258+e + 3*(j-92)
        assert issue["clock"]["credit"] == received["latestForeignCredit"]
    r = select(at29, "debit", 1, 91)["clock"]["credit"]
    a, b = (event["clock"]["credit"] for event in (arrival, answer))
    return r, a, b


def revised(q):
    """Relative to the reference reading Q87, no grant labels."""
    f, g, h = (q[j]-q[87] for j in (89, 92, 94))
    return 11 + (f >= 6), int(not ((f == 6 and g == 11) or (g <= 10 and h == 16)))


def distribution(R, Q):
    """Two separate histograms. The populations can be counts or exact fractions."""
    result = Counter()
    for r in {r for r, _ in R} | {r for r, _ in Q}:
        t = sum(n for (h, _), n in R.items() if h == r)
        p = Q[r, 1]
        left, right = R[r, r+1], R[r, r+3]
        if (t != Q[r, 0]+p or min(left, right, p-right, t-left-p) < 0
                or t != left+R[r, r+2]+right):
            raise ValueError("Incompatible reading frequencies")
        result[r+1, r+1] += left
        result[r+1, r+2] += p-right
        result[r+2, r+2] += t-left-p
        result[r+2, r+3] += right
    return +result


def adaptive(rows):
    """Can any first reading select a sufficient later reading for every branch?"""
    for i in range(27):
        for initial in {q[i] for q, w in rows}:
            part = [(q, w) for q, w in rows if q[i] == initial]
            if len({w for _, w in part}) == 1:
                continue
            if all(len({(q[j], w) for q, w in part}) > len({q[j] for q, w in part})
                   for j in range(i+1, 27)):
                break
        else:
            return True
    return False


def check():
    summary = {}
    projections, reply_pairs = set(), set()
    samples = {}
    for series in ARCHIVES:
        data = load(series)
        assert set(data) == {"3,3,0,0,0", "4,0,1,0,1"}
        first, second = data.values()
        assert first == second
        count, points = Counter(), set()
        for name, panels in data.items():
            assert set(panels) == {"0", "1"}
            for launch, cases in panels.items():
                e = int(launch)
                primary, extra, actual = Counter(), Counter(), Counter()
                for key, row in cases.items():
                    *supply, x, y = map(int, key.split("/"))
                    r, a, b = dates(row, e)
                    R, Q = (reports(row["16/"+peer]["events"]) for peer in ("29", "75"))
                    q = tuple(t["latestForeignCredit"] for t in row["16/75"]["events"]
                              if t["kind"] == "credit")
                    assert (R[87], Q[87], len(q)) == (228, 130, 27)
                    assert (R[91], R[92]) == (r, b)
                    w = b-a
                    assert a == r+1+x and w in (0, 1)
                    # Check the two neighbouring payments on the committed local words.
                    tape = lambda u: bytes.fromhex(row["words"][u])[row["split"][u]:]
                    assert tape("29").startswith(bytes([3]*x+[4]+[5]*w+[1]))
                    for u, gate, bit in (("14", 0, x), ("48", 2, w)):
                        first = tape(u)
                        i = next(i for i, c in enumerate(first) if c >= 3)
                        assert first[:i].count(gate) == bit
                    assert predict(Q[89], Q[92], Q[94])[0] == r
                    frozen = predict(Q[89], Q[92], Q[94]) == (r, w)
                    pred, wait = revised(Q)
                    assert (pred+R[87], R[92]-wait, R[92]) == (r, a, b)
                    primary[r, R[92]] += 1
                    extra[pred+R[87], wait] += 1
                    actual[a, b] += 1
                    count["total"] += 1
                    count["frozen"] += frozen
                    count["revised"] += 1
                    if series == "contacts":
                        s, m, z = supply
                        count["old_both"] += int(R[92] == 240+x+y and Q[94]-Q[93] == 2*(1-y))
                        count["wait_differs_from_bid"] += w != y
                        if s == m == 0:
                            assert R[92] == 240+x+y and Q[94]-Q[93] == 2*(1-y)
                    elif series == "direct":
                        assert frozen == (supply[0] != 0 or y != 0)
                    if not e and name.startswith("3,"):
                        samples[key if series == "contacts" else series+key] = (r, a, b, Q)
                    points.add((q, w))
                    reply_pairs.add((tuple(Q.values()), r, w))
                    projections.add((R[91], R[92], pred+R[87], wait, a, b))
                assert distribution(primary, extra) == actual
                if series == "contacts":
                    assert actual == {(240, 240): 2, (240, 241): 14, (241, 241): 6,
                                      (241, 242): 30, (242, 242): 4, (242, 243): 16}
        if series == "contacts":
            assert not adaptive(points)
        summary[series] = dict(count)
    assert summary == {
        "contacts": dict(total=288, frozen=288, revised=288, old_both=72, wait_differs_from_bid=128),
        "direct": dict(total=48, frozen=40, revised=48),
        "cross": dict(total=32, frozen=24, revised=32),
    }
    # Check each point mass. Additivity proves the formula for arbitrary mixtures.
    for r, reply, origin, wait, a, b in projections:
        assert distribution(Counter({(r, reply): 1}), Counter({(origin, wait): 1})) == {(a, b): 1}
    assert len(projections) == 8
    winners = []
    for i, j, k in combinations(range(9), 3):
        keys = {(q[i], q[j], q[k], r, w) for q, r, w in reply_pairs}
        if len(keys) == len({item[:3] for item in keys}):
            winners.append((87+i, 87+j, 87+k))
    assert winners == [(89, 92, 94), (89, 93, 94)]
    check_mixtures(samples)
    return summary


def check_mixtures(samples):
    # R91, R92 and two fixed Q replies. Look first for pointwise ambiguities.
    survivors = []
    for i, j in combinations(range(87, 96), 2):
        rows = {(r, b, q[i], q[j], b-a) for r, a, b, q in samples.values()}
        if len(rows) == len({row[:4] for row in rows}):
            survivors.append((i, j))
    assert survivors == [(92, 94)], survivors

    def marginal(keys):
        pair = [samples[k] for k in keys]
        return (sorted((r, b) for r, a, b, q in pair),
                sorted((q[92], q[94]) for r, a, b, q in pair),
                sorted((a, b) for r, a, b, q in pair))
    left = marginal(["0/1/1/0/1", "1/2/0/0/1"])
    right = marginal(["0/2/0/0/1", "1/1/1/1/0"])
    assert left[:2] == right[:2] and left[2] != right[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
