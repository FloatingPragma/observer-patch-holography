"""Learn quiet and active responses without training on a solitary release."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SITES = range(38)
CELLS = {(u, d) for u in SITES for d in range(3)}


def data(file, digest, compressed=False):
    raw = (HERE / file).read_bytes()
    body = decompress(raw)
    assert sha256(raw if compressed else body).hexdigest() == digest
    return json.loads(body)


def books(row):
    return list(map(bytes.fromhex, row["books"]))


def inputs():
    base = data(
        "../charge/junctions/return_probe/held/calibration.json.gz",
        "d6a4962d3e9aae0a212c39cb0349ad179e2ef731c4c7d25921e8f14dfa70c465",
        True,
    )
    more = data(
        "continued.json.gz",
        "ed31e5b20c72c15fa39366b4e5abc3447e2517ce1a4ba6cbb8ef66420c92e096",
    )
    pre = {r["seed"]: books(r) for r in base["openings"] + more if not r.get("reverse")}
    assert sorted(pre) == list(range(5000, 5072))
    near, order = base["near"], base["priority"][0]
    reach = {40}
    for u in SITES:
        assert len(set(near[u])) == 3
        assert all(v == 40 or v in SITES and u % 2 != v % 2 for v in near[u])
        assert sorted(v for v in order[u] if v >= 0) == sorted(
            v for v in SITES if u in near[v]
        )
    for _ in SITES:
        reach.update(u for u in SITES if reach.intersection(near[u]))
    assert reach == set(SITES) | {40}
    return pre, near, order


def signed(seq, near, order, granted=(), start=None):
    """Check both ends of every internal payment. Isolate single issues."""
    records = Counter()
    deliveries = defaultdict(list)
    receipts = defaultdict(list)
    quiet = set()
    assert len(seq) == 38
    for u, w in enumerate(seq):
        if start is None:
            s = 4
            d = next(x % 8 for x in w if x % 8 < 3)
            mask = next(x >> 3 for x in w if x % 8 < 3)
        else:
            s = 1 + (u in granted)
            d = (start[u][-1] % 8 + 1) % 3
            mask = 31
        for j, x in enumerate(w):
            slot = x % 8
            if slot < 3:
                assert slot == d and s > 0 and x >> 3 == mask
                if (
                    s == 2
                    and mask == 31
                    and j
                    and w[j - 1] % 8 >= 3
                    and (j + 1 == len(w) or w[j + 1] % 8 >= 3)
                ):
                    assert w[j - 1] >> 3 == 31
                    records[u, d, w[j - 1] % 8] += 1
                v = near[u][d]
                if v != 40:
                    deliveries[u, v].append(mask)
                d = (d + 1) % 3
                s -= 1
            else:
                assert 3 <= slot < 6 and order[u][slot - 3] >= 0
                mask |= x >> 3
                receipts[order[u][slot - 3], u].append(x >> 3)
                s += 1
        assert s == 1 and mask == 31
        if start is None:
            assert set(x % 8 for x in w if x % 8 < 3) == {0, 1, 2}
            assert w[-1] % 8 < 3 and w[-1] >> 3 == 31
        quiet.add((u, d))
    assert deliveries == receipts
    return quiet, records


def calibrate(pre, near, order):
    clear = {}
    single = Counter()
    for seed, seq in pre.items():
        stop, records = signed(seq, near, order)
        if seed == 5007:
            assert sum(records.values()) == 633
            assert {(u, d) for u, d, p in records} == CELLS
            continue
        clear[seed] = stop
        single.update(records)
    assert CELLS - set.union(*(q for s, q in clear.items() if s < 5071)) == {(34, 1)}
    assert (19, 1) in clear[5003]
    assert len(pre[5071][34]) == 111
    quiet = set.union(*clear.values())
    assert quiet == CELLS
    assert set(single) == {
        (u, d, 3 + i) for u, d in CELLS for i, v in enumerate(order[u]) if v >= 0
    }
    assert (len(single), min(single.values()), sum(single.values())) == (324, 21, 43951)
    group = data(
        "lane.json.gz",
        "c06943520d33f587050e374f1b69614701fee8a2a6e721ba6d7aec567fd00a1b",
    )
    assert [(r["lane"], r["seed"]) for r in group] == list(
        run_path(str(HERE / "lane.py"))["selections"](pre)
    )
    starts = Counter()
    for r in group:
        initial = pre[r["seed"]]
        paid = range(r["lane"], 38, 2)
        seq = books(r)
        signed(seq, near, order, paid, initial)
        for u in paid:
            d = (initial[u][-1] % 8 + 1) % 3
            assert seq[u][0] == 248 + d
            assert len(seq[u]) == 1 or seq[u][1] % 8 >= 3
            starts[u, d] += 1
    assert set(starts) == CELLS and sum(starts.values()) == 266
    print(
        "Independent calibration. Quiet, incoming, grant",
        len(quiet),
        len(single),
        len(starts),
    )
    return quiet, single, starts


def controls(pre, near, order):
    """Reconstruct opening visits for the two changed rules only."""
    for seed, seq in pre.items():
        stock = [4] * 38
        tape = [[] for _ in SITES]
        hands = [next(x % 8 for x in w if x % 8 < 3) for w in seq]
        lane = idle = 0
        seen = set()
        while idle < 2:
            sent = set()
            for u in range(lane, 38, 2):
                if stock[u] == 1:
                    seen.add((u, hands[u]))
                if u == 0 and stock[u] == 2 and hands[u] == 0:
                    assert tape[u][-1] >= 3
                for _ in range(min(3, stock[u] - 1)):
                    d = hands[u]
                    sent.add((u, near[u][d]))
                    tape[u].append(d)
                    stock[u] -= 1
                    hands[u] = (d + 1) % 3
            for v in range(1 - lane, 38, 2):
                for i, u in enumerate(order[v]):
                    if (u, v) in sent:
                        tape[v].append(3 + i)
                        stock[v] += 1
            lane ^= 1
            idle = 0 if sent else idle + 1
        assert tape == [[x % 8 for x in w] for w in seq]
        if seed == 5007:
            assert len(seen) == 100 and (19, 1) not in seen
            assert hands[0] == 0 and near[0][:2] == [3, 11]
            u = 0
            stock[u] += 1
            for v in (3, 12, 15, 10, 19, 10, 1):
                assert stock[u] == 2 and near[u][hands[u]] == v
                assert not (u % 2 and stock[19] == 1 and hands[19] == 1)
                stock[u] -= 1
                hands[u] = (hands[u] + 1) % 3
                stock[v] += 1
                u = v
            assert hands[19] == 1
            for u, v in ((1, 4), (19, 30)):
                assert near[u][hands[u]] == v
                stock[u] -= 1
                stock[v] += 1
            assert [(i, x) for i, x in enumerate(stock) if x != 1] == [
                (4, 2),
                (19, 0),
                (30, 2),
            ]


def forecast(initial, near, order, tables, source):
    quiet, incoming, starts = tables
    hands = [(w[-1] % 8 + 1) % 3 for w in initial]
    assert set(enumerate(hands)) <= quiet
    u = source
    last = None
    seq = [bytearray() for _ in SITES]
    while u != 40:
        d = hands[u]
        if last is None:
            assert (u, d) in starts
        else:
            assert (u, d, last) in incoming
        seq[u].append(248 + d)
        hands[u] = (d + 1) % 3
        assert (u, hands[u]) in quiet
        v = near[u][d]
        if v != 40:
            last = 3 + order[v].index(u)
            seq[v].append(248 + last)
        u = v
    return seq


def verify(predicted, initial):
    target = data(
        "../charge/coverage/signed_exits/arrival/books.json.gz",
        "fcc5b232301ad7cf4b86bbcc6f33ee2ad089d4d7f54be82483309b15abbd6ac7",
        True,
    )
    n = m = 0
    assert len(predicted) == 38
    for source, (seq, (raw, events, packets)) in enumerate(
        zip(predicted, target["flights"], strict=True)
    ):
        assert {str(u): w.hex() for u, w in enumerate(seq)} == raw
        assert len(events) == 38
        for u, w in enumerate(seq):
            tick = (len(initial[u]) - 3) // 2
            assert target["opening"][u][-1]["clock"]["credit"] == tick
            for j, (x, row) in enumerate(zip(w, events[u], strict=True)):
                assert row.get("grantsSincePrevious", []) == (
                    [1] if u == source and not j else []
                )
                assert row["owner"] == [str(u // 2), u % 2]
                if x % 8 >= 3:
                    m += 1
                    tick += 1
                    assert row["kind"] == "credit"
                else:
                    n += 1
                    assert row["kind"] == "debit"
                assert (
                    row["clock"]["credit"] == tick
                    and row["version"] == len(initial[u]) + j + 1
                )
    assert (n, m) == (1879, 1841)
    print("Matched known singles. Issues and working receipts", n, m)
    return target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pre, near, order = inputs()
    tables = calibrate(pre, near, order)
    controls(pre, near, order)
    verify([forecast(pre[5007], near, order, tables, u) for u in SITES], pre[5007])
