"""Two local receipt counters and a separate causal-order consistency test."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, K, B, PROBE = 32674335, 32674328, 32674330, 32674325


def load(name, digest):
    raw = (HERE / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(gzip.decompress(raw))


def local_clocks(chart, words):
    """Match the nth payment on each working link without a global date."""
    issued, received, payers = defaultdict(list), defaultdict(list), defaultdict(list)
    for address, raw in words.items():
        u = int(address)
        outgoing, incoming = chart[u]
        hand = None
        for op in bytes.fromhex(raw):
            assert op < 6
            if op < 3:
                assert hand is None or op == hand
                hand = (op + 1) % 3
                issued[u, outgoing[op]].append(len(payers[u]))
            else:
                v = incoming[op - 3]
                assert v in chart and u in chart[v][0]
                payers[u].append(v)
                received[v, u].append(len(payers[u]))
    assert {e: len(a) for e, a in issued.items() if e[1] != -1} == {
        e: len(a) for e, a in received.items()
    }
    return issued, received, payers


def gaps(data, root=None):
    issued, received, payers = data
    counts = Counter()
    for edge, dates in received.items():
        if len(dates) == 1:
            counts["once"] += 1
        for j, (a, b) in enumerate(zip(dates, dates[1:])):
            dt = issued[edge][j+1] - issued[edge][j]
            counts[a == 1, dt, b-a] += 1
            if root is not None:
                assert dt == 3 and (b-a == 3 or (a == 1 and 1 <= b-a < 3))
    if root is not None:
        for u, row in payers.items():
            tail = row[int(u != root):]
            assert len(set(tail[:3])) == min(3, len(tail))
            assert tail[3:] == tail[:-3]
    return counts


def follow(chart, words, root, drain=-1):
    """Stitch a single flight from its two-sided entries, never a batch."""
    pending = {int(u): iter(bytes.fromhex(t)) for u, t in words.items()}
    path = [root]
    while True:
        u = path[-1]
        op = next(pending[u], None)
        if op is None:
            break
        assert op < 3
        v = chart[u][0][op]
        path.append(v)
        if v == drain:
            break
        assert v in pending
        reply = next(pending[v], -1)
        assert 3 <= reply < 6 and chart[v][1][reply-3] == u
    assert all(next(it, None) is None for it in pending.values())
    return path


def periods(receipts, split=2):
    """Online existence witness. Fractions are arbitrary order coordinates."""
    assert split >= 2
    dates = defaultdict(list)
    due = deque()
    now = Fraction(-1)
    for u in receipts:
        row = dates[u]
        if len(row) >= 3:
            at = row[-3] + 1
        elif due:
            at = now + (due[0]-now)/split
        else:
            at = now + 1
        assert at > now
        while due and due[0] <= at:
            due.popleft()
        due.append(at + 1)
        row.append(at)
        now = at
    return dates


def obstruction(receipts):
    """Indices count from one at each home. Ignore the first receipt."""
    positions = defaultdict(list)
    for i, u in enumerate(receipts):
        positions[u].append(i)
    for step, v, j, k, l, m in ((1, 41, 4, 2, 4, 5), (2, 22, 5, 3, 5, 7)):
        a, b = positions[7], positions[v]
        def inside(x, i, y, h):
            return x[i-1] < y[h-1] < y[h-1+step] < x[i-1+step]
        assert inside(a, j, b, k) and inside(b, l, a, m)


def complete(data):
    one, batch = Counter(), Counter()
    for level in range(5):
        for seed in (1477, 2026):
            key = f"{level}/{seed}"
            pair = data[key]
            assert set(pair) == {"1", "12"}
            for mode in ("1", "12"):
                trial = pair[mode]
                chart = {int(h): row for h, row in trial["chart"].items()}
                words, = trial["shots"]
                clocks = local_clocks(chart, words)
                assert sum(len(a) for (_, v), a in clocks[0].items() if v == -1) == int(mode)
                if mode == "12":
                    batch.update(gaps(clocks))
                    continue
                one.update(gaps(clocks, 0))
                path = follow(chart, words, 0)
                assert path[-1] == -1
                receipts = path[1:-1]
                periods(receipts)
                if key == "1/1477":
                    obstruction(receipts)
                    assert periods(receipts) != periods(receipts, 3)
    assert one == Counter({"once": 3749, (False, 3, 3): 2941, (True, 3, 3): 755,
                           (True, 3, 1): 143, (True, 3, 2): 351})
    del batch["once"]
    eligible = sum(n for (first, _, _), n in batch.items() if not first)
    assert (eligible, batch[False, 3, 3]) == (43682, 37461)


def bounded(data):
    coverage = 0
    for radius in (8, 16, 24):
        for seed in (0, 1477, 2026):
            panel = data[f"202/{radius}/{seed}"]
            assert set(panel) == {"flight", "direct", "blank"}
            for arm, trial in panel.items():
                chart = {int(h): row for h, row in trial["chart"].items()}
                setup, words = trial["shots"]
                if arm == "flight":
                    assert follow(chart, setup, 32674318) == [32674318, 32674315, B]
                else:
                    assert not setup
                path = follow(chart, words, PROBE)
                if arm == "blank":
                    assert path == [PROBE, B]
                    continue
                if arm == "direct":
                    original = panel["flight"]["shots"][1]
                    assert words != original
                    assert all(words[str(h)] == original[str(h)] for h in (N, K))
                    native = {int(h): row for h, row in panel["flight"]["chart"].items()}
                    assert all(native[h] == chart[h] for h in chart.keys() & native.keys())
                    other = follow(native, original, PROBE)
                    j = next(i for i, (a, b) in enumerate(zip(path, other)) if a != b)
                    assert path[j-1] in (32674315, 32674318)
                assert path[:4] == [PROBE, B, N, K]
                clocks = local_clocks(chart, words)
                gaps(clocks, PROBE)
                periods(path[1:] if path[-1] != -1 else path[1:-1])
                expected = [1] if (radius, seed) == (8, 1477) else [1, 4]
                assert clocks[0][N, K] == clocks[1][N, K] == expected
                assert clocks[0][K, N] == [3] and clocks[1][K, N] == [2]
                coverage += int(arm == "flight" and len(expected) == 2)
    assert coverage == 8


def main():
    data = load("books.json.gz", "af97617e8e2e76d4f699e6a703757a44e5da69c69674e0e4e36a13d1ef95daeb")
    assert len(data) == 19
    complete(data)
    bounded(data)
    print("Three-credit intervals agree on 2,941 eligible repeats. The batch has 6,221 misses.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
