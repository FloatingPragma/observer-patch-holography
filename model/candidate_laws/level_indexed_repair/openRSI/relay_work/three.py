"""Three local receipt lists predict the later grouping of far returns."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "check.py"))
M = run_path(str(HERE / "mixed.py"))
V = run_path(str(HERE / "recurrence.py"))
P, D, IDS = (R[k] for k in ("P", "D", "IDS"))
PICKS = ((0, 2), (0, 5), (0, 6), (2, 3), (2, 4), (2, 5), (3, 5), (3, 6))
WATCH = (40, 19, 38, 3)
SHA = "fdf9df2e370f3b7398b7cfd13f27a0ec7595eec70f07a5ce67adefb917428e2e"


def measure(pair, raw, reports, partners, prefix=False):
    words = dict(zip(IDS, map(bytes.fromhex, raw), strict=True))
    charts = dict(zip(WATCH, reports + partners, strict=True))
    home, near, relay, other, opposite, far = D["outside"](pair)
    channels = []
    for u in (home, far, pair[1], pair[0], other):
        issues = tuple(
            j-i for i, j in enumerate(t for t, d in enumerate(words[u]) if d >= 3)
        )
        if u in charts:
            channel = tuple(zip(issues, charts[u], strict=True))
        else:
            channel = issues
        assert len(channel) >= 20
        channels.append(channel[:20])
    if prefix:
        return tuple(channels)
    turns = [0]*160
    for cost, _ in channels[1]:
        assert not cost % 3
    count = 0
    for d in words[far]:
        if d < 3:
            count += 1
        else:
            assert count and count % 3 == 0
            turns[count//3-1] += 1
    assert count == 480 and max(turns) == 1
    return tuple(channels), R["response"](turns)


def signature(channels):
    return tuple(channels[j][n-1] for j, n in PICKS)


def histories():
    reports = {}
    for archive in ("source", "others"):
        for pr, pair, doors, first, prep, m, at, raw, f, sale in R["load"](archive):
            if m == 48:
                key = pr, tuple(pair), tuple(doors), first, prep
                assert key not in reports
                reports[key] = at, raw, f, sale
    assert len(reports) == 1296
    for pr, pair, doors, first, prep, pair_id, amount, pos, words, g, bought in R["load"]("register"):
        if amount != 5:
            continue
        key = pr, tuple(pair), tuple(doors), first, prep
        at, raw, f, sale = reports.pop(key)
        assert pair_id == [38, 3] and (pos, words, bought) == (at, raw, sale)
        yield key, *measure(tuple(pair), raw, f, g)
    assert not reports


def minimal(data):
    # Every pair giving opposite answers needs a selected position where
    # their readings differ. Remove redundant supersets before branching.
    unique = {}
    for _, channels, starts in data:
        flat = sum(channels, ())
        assert unique.setdefault(flat, starts) == starts
    assert len(unique) == 402
    masks = set()
    for a, u in unique.items():
        if u == 8:
            continue
        for b, v in unique.items():
            if v == 8:
                masks.add(sum(1 << i for i, (x, y) in enumerate(zip(a, b)) if x != y))
    essential = []
    for mask in sorted(masks, key=int.bit_count):
        if not any(mask & m == m for m in essential):
            essential.append(mask)
    assert len(essential) == 166 and 0 not in masks
    keep = sum(1 << (j*20+n-1) for j, n in PICKS)
    assert keep.bit_count() == 8 and all(keep & mask for mask in masks)
    enabled = [
        sum(1 << i for i, m in enumerate(essential) if m & (1 << k)) for k in range(100)
    ]

    def possible(remaining, budget):
        if not remaining:
            return True
        if not budget:
            return False
        options = essential[(remaining & -remaining).bit_length()-1]
        while options:
            k = (options & -options).bit_length()-1
            if possible(remaining & ~enabled[k], budget-1):
                return True
            options &= options-1
        return False

    assert not possible((1 << len(essential))-1, 7)
    print("Groups, difference sets, minimal sets", len(unique), len(masks), len(essential))


def ambiguity(data, read):
    groups = defaultdict(set)
    for key, c, u in data:
        groups[read(key, c)].add(u)
    return len(groups), sum(len(values) > 1 for values in groups.values())


def compare(data):
    def registered(k, c):
        pr, pair, doors, first, prep = k
        return first == D["outside"](pair)[0], c[:3]

    assert ambiguity(data, registered) == (380, 0)
    assert ambiguity(data, lambda k, c: c[:3]) == (376, 3)
    assert ambiguity(data, lambda k, c: signature(c)) == (329, 0)
    assert [ambiguity(data, lambda k, c: tuple(c[i] for i in group))
            for group in ((0, 2), (2, 3), (0, 3), (0, 2, 3))] == [
                (349, 3), (190, 14), (182, 15), (356, 0)
            ]
    def timed(n):
        def feature(key, c):
            pr, pair, doors, first, prep = key
            return pr, pair, first, c[0][:n], c[1][:n], c[2][:n]
        return feature

    assert ambiguity(data, timed(3)) == (1156, 4)
    assert ambiguity(data, timed(4)) == (1160, 0)
    minimal(data)


def replay(pair, doors, first, prep, m, priority, end, amount=5):
    # Match one issue to one receipt. Native reports are checked separately
    # from a bit mask tracing paths from the eight selected receipts.
    home, _, _, other, _, far = D["outside"](pair)
    worker = pair[1]
    who = (home, far, worker, pair[0], other)
    read = {(who[j], r): 1 << i for i, (j, r) in enumerate(PICKS)}
    initial = tuple(
        0 if u in (19, 40) else int(u not in pair or u == pair[prep-1]) for u in IDS
    )
    state = initial, doors
    words = {u: bytearray() for u in IDS}
    ticks = Counter()
    flags = Counter()
    stamps = {u: [0]*4 for u in IDS}
    lists = {u: [] for u in WATCH}
    cut, arrived, sale = None, None, None
    for step in range(320):
        state, out, received = V["half"](state, first + step, False)
        for u, row in zip(IDS, out, strict=True):
            words[u].extend(row)
        for v, row in zip(IDS, received, strict=True):
            for u in sorted(row, key=priority[v].index):
                words[v].append(3+priority[v].index(u))
                ticks[v] += 1
                flags[v] |= flags[u] | read.get((v, ticks[v]), 0)
                stamps[v] = list(map(max, stamps[v], stamps[u]))
                if v in WATCH:
                    j = WATCH.index(v)
                    stamps[v][j] += 1
                    lists[v].append(stamps[v][j ^ 1])
                if v == worker and flags[v] == 255 and arrived is None:
                    arrived = ticks[v]
        if cut is None and ticks[worker] >= m:
            assert all(ticks[u] >= 20 for u in (home, far, worker, pair[0], other))
            assert arrived is not None and arrived < m
            cut = len(words[worker])
            if not end:
                break
            stock, hand = state
            stock = list(stock)
            i = IDS.index(worker)
            q = min(3, max(0, stock[i]-1))
            job = tuple((hand[i]+k) % 3 for k in range(3))
            sale = [[[0]*q+[1]*(3-q), R["signed_job"](priority, 0, worker, (), job)]]
            stock[i] += amount
            state = tuple(stock), hand
    assert cut is not None
    books = [words[u].hex() for u in IDS]
    f, g = ([lists[u] for u in group] for group in (WATCH[:2], WATCH[2:]))
    return arrived, cut, books, f, g, sale


def forecast(data):
    table = {}
    due = Counter()
    for key, channels, starts in data:
        pr, pair, doors, first, prep = key
        arrival, _, raw, f, g, _ = replay(pair, doors, first, prep, 48, P["slots"](pr), False)
        due[arrival] += 1
        prefix = measure(pair, raw, f, g, prefix=True)
        assert prefix == channels
        if not pr and pair == (21, 38):
            assert table.setdefault(signature(prefix), starts) == starts
    assert len(table) == 255
    assert due == {8: 64, 9: 318, 10: 398, 11: 304, 12: 182, 13: 30}
    print("Paths at 48", due, flush=True)
    expected = set(M["menu"](D))
    priority = M["slots"](D)
    total, paths = Counter(), Counter()
    used = set()
    contents = decompress((HERE / "mixed.json.gz").read_bytes())
    assert sha256(contents).hexdigest() == SHA
    for pair, doors, first, prep, at, raw, f, g, bought in json.loads(contents):
        pair, doors = tuple(pair), tuple(doors)
        expected.remove((pair, doors, first, prep))
        channels, starts = measure(pair, raw, f, g)
        prediction = table[signature(channels)]
        used.add(signature(channels))
        assert starts == prediction
        result = replay(pair, doors, first, prep, 51, priority, True)
        assert result[1:] == (at, raw, f, g, bought)
        paths[result[0]] += 1
        total[pair, starts] += 1
    assert not expected and used == set(table)
    assert total == {(pair, u): n for pair in D["PAIRS"] for u, n in ((8, 192), (4, 132))}
    assert paths == {8: 54, 9: 166, 10: 170, 11: 176, 12: 72, 13: 10}
    print("Forecast", total, "paths at 51", paths)



def repeats(data):
    # Index the recurrence by the far sponsor's turns. Three thresholds
    # represent all later ones after the passive four-turn repeat begins.
    bounds = Counter()
    for key, _, measured in data:
        pr, pair, doors, first, prep = key
        home, _, _, _, _, far = D["outside"](pair)
        src, receiver = IDS.index(pair[1]), IDS.index(far)
        balance = tuple(
            0 if u in (19, 40) else int(u not in pair or u == pair[prep-1])
            for u in IDS
        )
        state = balance, doors
        if first != far:
            state, _, due = V["half"](state, home, pr)
            assert not due[src] and not due[receiver]

        def turn(before):
            inside, _, _ = V["half"](before, far, pr)
            out, _, paid = V["half"](inside, home, pr)
            return out, len(paid[src]), len(paid[receiver])

        before = [(state, 0)]
        for _ in range(15):
            state, credit, _ = turn(state)
            before.append((state, before[-1][1] + credit))
        assert any(
            s == before[t+4][0] and count+3 == before[t+4][1] and count <= 5
            for t, (s, count) in enumerate(before[:11])
        )
        for m in (6, 7, 8):
            t = next(j for j, (s, n) in enumerate(before) if n >= m)
            stock, hand = before[t][0]
            changed = list(stock)
            changed[src] += 5
            future = [(tuple(changed), hand)]
            bits = []
            for _ in range(11):
                out, _, bit = turn(future[-1])
                assert bit in (0, 1)
                future.append(out)
                bits.append(bit)
            p = next(j for j in range(8) if future[j] == future[j+4])
            word = bits[p:p+4]
            assert sum(word) == 2
            assert 4*sum(word[j-1] < word[j] for j in range(4)) == measured
            bounds[m] = max(bounds[m], t+p)
    assert bounds == {6: 18, 7: 18, 8: 20}
    print("Last boundary before the repeating words", bounds)


def controls(data):
    codes = run_path(str(HERE / "contrast.py"))["DOORS"]
    buf = decompress((HERE / "contrast.json.gz").read_bytes())
    assert sha256(buf).hexdigest() == "e47856b748060b4b3c5fd869f5334927e1390ccaeafe7c749109df8ddcf17957"
    original = {key: (signature(c), u) for key, c, u in data}
    expected = set(product((False, True), codes))
    same = set()
    for pr, code, at, raw, f, g, bought in json.loads(buf):
        expected.remove((pr, code))
        pair, doors = (21, 38), tuple(map(int, code))
        channels, starts = measure(pair, raw, f, g)
        assert starts == (4 if code == codes[0] else 8)
        result = replay(pair, doors, 19, 1, 48, P["slots"](pr), True, amount=1)
        assert result[1:] == (at, raw, f, g, bought)
        early, old_starts = original[pr, pair, doors, 19, 1]
        assert signature(channels) == early
        same.add((early, old_starts))
    print("One-grant control, original signature and starts", same)
    assert not expected and len(same) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = list(histories())
    compare(data)
    controls(data)
    repeats(data)
    forecast(data)
