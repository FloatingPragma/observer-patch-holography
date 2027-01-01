"""Count the unseen extra payments between two returns. Hold out F's intake."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns"
)
T = run_path(str(LAB / "read.py"))


def audit(sites, chart, funds, rotation, run, leaf=0):
    """Replay to rest. Uses the same numbered contacts as the earlier books."""
    p, h, d, _, _, f, y = sites
    stock = Counter({u: 321 if u in (p, h) else funds if u == d else 1 for u in sites})
    hand = Counter({f: rotation, y: leaf})
    logs = defaultdict(bytearray)
    credit = Counter()
    known = {u: Counter() for u in (h, y)}
    seen = {u: [] for u in (h, y)}
    carried = [0]
    lane = idle = 0
    while idle < 2:
        incoming = defaultdict(list)
        changed = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                changed = True
                k = hand[u]
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                logs[u].append(k)
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    incoming[v].append(chart[v][1].index(u))
        for v, doors in incoming.items():
            assert len(doors) == len(set(doors))
            for slot in sorted(doors):
                u = chart[v][1][slot]
                if v == h and u == p:
                    carried.append(known[y][p])
                credit[v] += 1
                logs[v].append(3 + slot)
                stock[v] += 1
                for a, rows in known.items():
                    rows[v] = credit[v] if a == v else max(rows[v], rows[u])
                    if v in seen and a != v:
                        seen[v].append(rows[v])
        idle = 0 if changed else idle + 1
        lane = 1 - lane
    assert stock[-1] == run["loss"] and max(n for u, n in stock.items() if u >= 0) == 1
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert run["marks"] == [seen[y], seen[h]]
    return sum(credit.values()), carried


def reports(p, h, chart, run, marks):
    """At H, join Y's (or X's) earlier H marks to the first mention of each leaf receipt."""
    incoming = [
        chart[h][1][b - 3] for b in bytes.fromhex(run["words"][str(h)]) if b >= 3
    ]
    out, back = marks
    assert len(incoming) == len(back)
    direct = [0]
    for i, u in enumerate(incoming, 1):
        if u == p:
            direct.append(i)
    count = [0]
    for u in incoming:
        count.append(count[-1] + (u == p))
    last = 0
    for i, k in enumerate(back, 1):
        if k == last:
            continue
        assert k > last
        last = k
        q = count[i]
        if 24 < q <= 88:
            assert k >= 2
            t = out[k - 1]
            first = count[t]
            heard = q + (incoming[i - 1] != p)
            assert back[direct[heard] - 1] == k and back[direct[heard - 1] - 1] < k
            yield (
                (t, i),
                (
                    k,
                    first,
                    first - count[out[k - 2]],
                    q - first,
                    heard - first,
                    incoming[i - 1],
                ),
            )


def original(source):
    counts = Counter()
    for lab in source:
        p, h, *_ = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        for arm, run in lab["runs"].items():
            T["replay"](lab["sites"], chart, arm, run, lab["marks"])
            a, b = [
                dict(reports(p, h, chart, run, lab["marks"][tag + arm])) for tag in "XY"
            ]
            for j, events in enumerate((a, b), 1):
                assert len(events) == j * 8
                for _, _, gap, age, _, u in events.values():
                    assert gap in ((3,) if j == 1 else (1, 2))
                    assert age == 3 and u == p
                    counts[j] += 1
            shared = sorted(a.keys() & b.keys())
            counts["matched"] += len(shared)
            for x, y in zip(shared, shared[1:]):
                assert [sum(x < key < y for key in s) for s in (a, b)] == [0, 1]
                counts["between"] += 1
    assert counts == {1: 48, 2: 96, "matched": 16, "between": 14}
    print("Original books", dict(counts))


def bursts(sites, chart, run):
    """At F keep just the tail of the paying burst. Separately keep entire groups for scoring."""
    p, _, d, _, _, f, y = sites
    word = bytes.fromhex(run["words"][str(f)])
    groups = iter(groupby(word, lambda b: b >= 3))
    tails = {}
    sealed = [None]
    for j in range(1, 92):
        sign, g = next(groups)
        receipts = [chart[f][1][c - 3] for c in g]
        flag, g = next(groups)
        issues = [chart[f][0][c] for c in g]
        assert sign and not flag and len(issues) == len(receipts)
        assert (
            set(receipts) <= {p, d, y}
            and len(set(receipts)) == len(receipts)
            and p in receipts
        )
        if y in issues:
            tails[len(tails) + 1] = (j, len(issues) - 1 - issues.index(y))
        sealed.append(receipts)
    return tails, sealed


def check():
    original_raw = decompress((LAB / "books.json.gz").read_bytes())
    assert sha256(original_raw).hexdigest() == T["DIGEST"]
    source = json.loads(original_raw)
    original(source)
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "8b97c830ded3b51f61fe470f0c2de965682426182dfa8b0397ca81a48e17f234"
    )
    data = json.loads(raw)
    ages = Counter()
    windows = Counter()
    spans = Counter()
    direct = Counter()
    seen = 0
    for lab, ref in zip(data, source, strict=True):
        sites = lab["sites"]
        assert sites == ref["sites"]
        p, h, d, _, _, f, y = sites
        chart = {int(k): v for k, v in lab["chart"].items()}
        assert all(v == ref["chart"][str(u)] for u, v in chart.items())
        assert set(lab["runs"]) == {f"{n}/{r}" for n in (1, 49, 321) for r in range(3)}
        for arm, run in lab["runs"].items():
            funds, rotation = map(int, arm.split("/"))
            count, carried = audit(sites, chart, funds, rotation, run)
            seen += count
            if arm == "321/0":
                assert run["words"] == ref["runs"]["free"]["words"]
                assert run["marks"] == ref["marks"]["Yfree"]
            tails, sealed = bursts(sites, chart, run)
            events = list(dict(reports(p, h, chart, run, run["marks"])).values())
            for k, t, gap, age, p_age, via in events:
                j, b = tails[k]
                assert (
                    j == t + 1
                    and b in (0, 1)
                    and y not in sealed[j]
                    and y in sealed[j + 1]
                )
                if funds == 321:
                    assert 1 <= gap <= 2 and age == 3
                ages[funds, age] += 1
                # Subsequent test. F's cyclic order determines whether P gets skipped.
                skip = (
                    chart[f][0][(chart[f][0].index(y) + 1) % 3] == p
                    and b
                    and tails[k + 1] == (j + 1, 0)
                )
                assert p_age == 3 + int(skip)
                assert carried[t + p_age - 1] < k == carried[t + p_age]
                assert via == p or (via == 1728322 and skip)
                direct[p_age, via == p] += 1

            def estimate(a, z):
                k0, t0, *_ = a
                k1, t1, *_ = z
                m, r = divmod(k1 - k0, 3)
                assert not r and m >= 1
                baseline = 8 * m - (t1 - t0)
                correction = tails[k1][1] - tails[k0][1]
                interval = sealed[t0 + 2 : t1 + 2]
                assert sum(y in group for group in interval) == m
                actual = sum(d in group for group in interval)
                assert baseline + correction == actual
                return m, baseline, correction

            for a, z in zip(events, events[1:]):
                m, pred, e = estimate(a, z)
                assert m == 1
                windows[pred, e] += 1
            spans[estimate(events[0], events[-1])[2]] += 1
    print(seen, "receipts", dict(ages), dict(direct))
    print("Adjacent", dict(windows), "whole", dict(spans))
    assert direct == {(3, True): 215, (4, True): 15, (4, False): 6}
    assert ages[321, 3] == 96 and sum(windows.values()) == 218
    assert spans == {-1: 3, 0: 13, 1: 2}
    assert sum(n for (v, e), n in windows.items() if e) == 31


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
