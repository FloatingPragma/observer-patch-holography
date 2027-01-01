"""A common port tariff at receipt dates on the 12 runs of THIRD."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "third.py"))
R, F = T["R"], T["F"]
# In gateway order 0,1,7. The absent constant on 18 -> 7 takes the variable price m.
TABLE = {
    7: {"credit": (1, 1, 0), "debit": (1, 7, 25)},
    18: {"credit": (22, 1, 14), "debit": (0, 1, 1)},
}
GATE = (0, 1, 7)


def scores(row, h):
    """Return the constant and the coefficient of m at each receipt."""
    book = R["journal"](row, h)
    peers = {}
    u = k = 0
    cumulative = {}
    for v, e in enumerate(book[1:], 1):
        assert e["version"] == v and e["kind"] in TABLE[h]
        g = GATE.index(e["gateway"])
        assert peers.setdefault(g, e["peer"]) == e["peer"]
        z = TABLE[h][e["kind"]][g]
        u += z
        k += int(z == 0)
        if e["kind"] == "credit":
            i = R["tick"](e)
            assert i == len(cumulative) + 1
            cumulative[i] = (u, k)
        else:
            assert e["contact"][1] == g
            assert R["tick"](e) == len(cumulative)
    assert len({tuple(v) for v in peers.values()}) == 3
    return cumulative, peers


def direct(row):
    """Every direct ticket. Compare its source's last receipt to its destination receipt."""
    pairs = []
    for h, k, s in [(7, 18, 1), (18, 7, -1)]:
        sender = R["journal"](row, h)
        target = R["journal"](row, k)
        sends = [
            e
            for e in sender
            if e.get("peer") == target[0]["owner"] and e["kind"] == "debit"
        ]
        gets = [
            e
            for e in target
            if e.get("peer") == sender[0]["owner"] and e["kind"] == "credit"
        ]
        assert len(sends) == (55 if h == 7 else 36)
        for n, (a, b) in enumerate(zip(sends, gets, strict=True), 1):
            assert a["contact"] == b["contact"] and a["contact"][2] == n
            i, j = R["tick"](a), R["tick"](b)
            assert T["received"](row, h, i)["version"] < a["version"]
            pairs.append((i, j, s) if h == 7 else (j, i, s))
    return pairs


def serial(row, opening, paths, peers):
    """Match all 44 serial payment paths to the two journal suffixes."""
    assert len(paths) == 44
    start = {h: opening["opening"][str(h)] for h in TABLE}
    credit = {h: start[h][2] for h in TABLE}
    position = {h: credit[h] + start[h][3] for h in TABLE}
    for h in TABLE:
        assert R["tick"](R["journal"](row, h)[position[h]]) == credit[h]
    pairs = []
    for n, path in enumerate(paths, 1):
        for a, b in pairwise(path):
            for h, k, kind in ((a, b, "debit"), (b, a, "credit")):
                if h not in TABLE:
                    continue
                position[h] += 1
                e = R["journal"](row, h)[position[h]]
                assert e["kind"] == kind
                g = GATE.index(e["gateway"])
                assert k == opening["roster"][str(h)][0][g]
                assert e["peer"] == peers[h][g]
                if kind == "credit":
                    credit[h] += 1
                    pairs.append((credit[7], credit[18], 1 if h == 18 else -1))
                assert R["tick"](e) == credit[h]
        if n == 40:
            assert credit == {7: 140, 18: 103}
            training = len(pairs)
    for h in TABLE:
        assert position[h] + 1 == len(R["journal"](row, h))
    return pairs, training


def constants(pairs, x, y):
    # s=+1 requires Y-X positive. Return minimum signed constant by (s,m multiplier).
    limits = {}
    for i, j, s in pairs:
        a, u = x[i]
        b, v = y[j]
        key = s, v - u
        gap = s * (b - a)
        limits[key] = min(gap, limits.get(key, gap))
    return limits


def check(row, opening, paths, d, ref):
    assert opening["roster"]["7"][0] == [0, 16, 18]
    assert opening["roster"]["18"][0] == [7, 35, 9]
    x, xp = scores(row, 7)
    y, yp = scores(row, 18)
    assert xp[2] == R["journal"](row, 18)[0]["owner"]
    assert yp[0] == R["journal"](row, 7)[0]["owner"]
    links = direct(row)
    seq, n = serial(row, opening, paths, {7: xp, 18: yp})
    assert len(links) == 91 and n in (91, 96)
    assert len(seq) - n == (6 if (d, ref) == (52, 7) else 8)
    assert (6, 2, -1) in links
    assert (109, 69, -1) in seq[:n] and (112, 71, 1) in seq[:n]
    assert constants([(6, 2, -1), (109, 69, -1), (112, 71, 1)], x, y) == {
        (-1, -1): 2,
        (-1, 0): 233,
        (1, 0): -231,
    }
    assert constants(links, x, y) == {(-1, -1): 2, (1, 0): -231 if d == 33 else -227}
    assert constants(seq, x, y) == {(-1, -1): 217, (-1, 0): 233, (1, 0): -231}
    assert constants([(141, 104, 1)], x, y) == {(1, 0): -231 if d == 33 else -239}

    # Fixed example. One comparison uses a non-direct chain in B.
    def value(t):
        return t[0] + 231 * t[1]

    assert min(s * (232 + value(y[j]) - value(x[i])) for i, j, s in links + seq) == 1
    assert [value(x[i]) for i in (140, 141, 142)] == [9939, 9948, 10204]
    assert [232 + value(y[j]) for j in (104, 105, 106, 107)] == (
        [9949, 9964, 9966, 10219] if d == 33 else [9941, 9943, 9966, 10219]
    )
    return len(links), n, len(seq) - n


def verify(data, routes):
    T["verify"](data, routes)
    raw = decompress((HERE / "third.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == T["DIGEST"]
    added = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    old = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    checks = Counter()
    for label, panel in data.items():
        opening = prior[label]
        roster = {int(k): v for k, v in opening["roster"].items()}
        sink = opening["sink"]
        train = [
            F["R"]["route"](shot["grant"][0], shot["books"], roster, sink)[0]
            for shot in old[label]["train"]["shots"][:40]
        ]
        for d in (33, 52):
            key = f"21-{d}-1"
            for ref in (7, 33):
                row, tail = T["extend"](
                    panel[key], added[label][f"{d}/{ref}"], ref, roster, sink
                )
                checks[
                    check(row, opening, train + routes[label][key][:2] + tail, d, ref)
                ] += 1
    print("Direct tickets, serial train comparisons, later comparisons:", dict(checks))
    assert sum(checks.values()) == 12
    print("All 12 arms exactly when 231 < offset < 233 and offset < m+2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    R["main"](verify)
