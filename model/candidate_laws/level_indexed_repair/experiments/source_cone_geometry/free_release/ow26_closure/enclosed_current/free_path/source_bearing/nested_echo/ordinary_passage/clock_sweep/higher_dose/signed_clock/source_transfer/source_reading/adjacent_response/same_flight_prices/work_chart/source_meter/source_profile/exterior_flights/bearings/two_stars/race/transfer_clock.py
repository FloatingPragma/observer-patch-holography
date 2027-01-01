"""Compare 7 and 18 over 64 or 80 pairs with no common service clock."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "gateways.py"))
R, F = G["R"], G["F"]
PORTS = (0, 1, 7)
ORIGINAL = (232, 1, 1, 231, 1, 7, 25, 22, 1, 14, 231, 1, 1)
THROUGH = (1266, 5, 96, 1183, 40, 5, 102, 229, 5, 71, 1080, 5, 6)
LAST = (490, 1, 36, 428, 8, 1, 48, 65, 1, 11, 436, 1, 1)
TERMS = {
    (-1, 172, 140): 1,
    (1, 174, 143): 2,
    (-1, 195, 168): 2,
    (1, 214, 189): 1,
    (-1, 226, 203): 1,
    (1, 227, 204): 1,
}


def initial(row, opening, roster):
    # The opening may follow an issue. Date only completed receipts.
    values = {}
    current = {}
    for h in (7, 18):
        n, d = opening[h][2:4]
        ledger = R["journal"](row, h)[: 1 + n + d]
        count = Counter()
        peers = {}
        for e in ledger[1:]:
            assert peers.setdefault(e["gateway"], e["peer"]) == e["peer"]
            count[e["kind"], e["gateway"]] += 1
            current[h] = [count[k, j] for k in ("credit", "debit") for j in PORTS]
            if e["kind"] == "credit":
                values[h] = tuple(current[h])
        assert sum(values[h][:3]) == n and sum(current[h][3:]) == d
        for i, k in enumerate(roster[h][0]):
            if str(k) in row["journals"]:
                assert peers[PORTS[i]] == R["journal"](row, k)[0]["owner"]
    return current, values


def trace(row, panel, shots, pairs=64):
    roster = {int(k): v for k, v in panel["roster"].items()}
    opening = {int(k): v[:4] for k, v in panel["opening"].items()}
    stock, hand, c, d = F["zipcols"](opening)
    sink = panel["sink"]
    current, last = initial(row, opening, roster)
    known = {u: {} for u in roster}
    for u in last:
        known[u][u] = (c[u], last[u])
    results = []
    for t, home in enumerate((7, 20) * pairs):
        u = home
        path = [u]
        version = c[u] + d[u]
        while u != sink and stock[u]:
            j = hand[u]
            v = roster[u][0][j]
            d[u] += 1
            hand[u] = (j + 1) % 3
            if u in current:
                current[u][j + 3] += 1
            if v != sink:
                for h, a in known[u].items():
                    if h not in known[v] or known[v][h][0] < a[0]:
                        known[v][h] = a
                c[v] += 1
                if v in current:
                    current[v][roster[v][0].index(u)] += 1
                    known[v][v] = (c[v], tuple(current[v]))
                    if len(known[v]) == 2:
                        i, x = known[v][7]
                        j18, y = known[v][18]
                        s = 1 if v == 18 else -1
                        if (s, i, j18) == (-1, 275, 260):
                            assert u == 16 and t // 2 + 1 == 80
                        results.append((t // 2 + 1, (s, i, j18), G["gap"](x, y, s)))
            path.append(v)
            u = v
        if u != sink:
            stock[u] = 1
        if shots is not None:
            shot = shots[t]
            assert shot["grant"] == [home, version, 1] and shot["credit18"] == c[18]
            measured, _ = F["R"]["route"](home, shot["books"], roster, sink)
            assert path == measured
    return results


def test(label, rows):
    first = next(
        (n, k, G["dot"](ORIGINAL, g)) for n, k, g in rows if G["dot"](ORIGINAL, g) <= 0
    )
    assert first == (21, (-1, 142, 107), -7)
    if label == F["LONG"]:
        assert len(rows) == 301
        assert all(G["dot"](LAST, g) > 0 for n, k, g in rows)
        print(label, "positive through 64")
        return
    assert len(rows) == 303
    i = next(i for i, (n, k, g) in enumerate(rows) if k == (1, 227, 204))
    assert rows[i][0] == 60 and i == 282 and G["dot"](THROUGH, rows[i][2]) == -98
    assert all(G["dot"](THROUGH, g) > 0 for n, k, g in rows[:i])
    c = [(TERMS[k], g) for n, k, g in rows[: i + 1] if k in TERMS]
    assert len(c) == 6 and {k for n, k, g in rows[: i + 1] if k in TERMS} == set(TERMS)
    assert [
        (i + 1, n, G["dot"](THROUGH, g))
        for i, (n, k, g) in enumerate(rows)
        if k in TERMS
    ] == [
        (164, 37, 5),
        (169, 37, 5),
        (215, 46, 5),
        (255, 54, 5),
        (281, 60, 63),
        (283, 60, -98),
    ]
    assert G["combine"](c) == (0, -1) + (0,) * 11
    print(
        label, "first impossible at", rows[i][:2], "gap", G["dot"](THROUGH, rows[i][2])
    )


EXTENDED = (689, 1, 52, 65, 1, 1, 69, 83, 2, 16, 76, 1, 1)
EXTRA = {
    (-1, 195, 168): 1,
    (1, 214, 189): 1,
    (-1, 226, 203): 1,
    (1, 242, 221): 2,
    (-1, 275, 260): 1,
}


def follow(rows):
    assert len(rows) == 384
    first = next(
        (n, k, G["dot"](LAST, g)) for n, k, g in rows if G["dot"](LAST, g) <= 0
    )
    assert first == (65, (1, 240, 218), -1)
    assert all(G["dot"](EXTENDED, g) > 0 for n, k, g in rows[:382])
    assert rows[382][:2] == (80, (-1, 275, 260))
    assert G["dot"](EXTENDED, rows[382][2]) == -9
    terms = [(EXTRA[k], g) for n, k, g in rows[:383] if k in EXTRA]
    assert len(terms) == 5 and {k for n, k, g in rows[:383] if k in EXTRA} == set(EXTRA)
    assert [
        (i + 1, n, G["dot"](EXTENDED, g))
        for i, (n, k, g) in enumerate(rows)
        if k in EXTRA
    ] == [(211, 46, 2), (251, 54, 1), (277, 60, 2), (311, 66, 1), (383, 80, -9)]
    assert G["combine"](terms) == (0, -2) + (0,) * 11


def main():
    if not __debug__:
        raise SystemExit("Assertions required")
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    base = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    predicted = {}
    for label, panel in prior.items():
        row = base[label]["21-33-1"]
        predicted[label] = trace(row, panel, None)
        test(label, predicted[label])
    long = F["LONG"]
    source = base[long]["21-33-1"]
    prediction = trace(source, prior[long], None, 80)
    assert prediction[:301] == predicted[long]
    follow(prediction)
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    assert len(prior) == 3 and prior.keys() == trains.keys()
    for label, panel in prior.items():
        row = base[label]["21-33-1"]
        shots = trains[label]["train"]["shots"]
        assert len(shots) == 128
        assert trace(row, panel, shots) == predicted[label]
    fresh = decompress((HERE / "eighty.json.gz").read_bytes())
    assert (
        sha256(fresh).hexdigest()
        == "a413ad64a1b5a2b51dfdd6d34d2d0a4c337012e5f9a562a1d006a4212bf43508"
    )
    shots = trains[long]["train"]["shots"] + json.loads(fresh)
    assert len(shots) == 160
    measured = trace(source, prior[long], shots, 80)
    assert measured == prediction
    follow(measured)
    print(
        "384 old and 32 new paths match. Third opening fails on pairs 65 and 80 as predicted."
    )


if __name__ == "__main__":
    main()
