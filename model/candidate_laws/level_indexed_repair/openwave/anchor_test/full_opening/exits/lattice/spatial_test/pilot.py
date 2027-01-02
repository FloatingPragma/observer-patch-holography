"""Which payments can the other books date? See PILOT.md."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RHYTHM = HERE.parents[1] / "rhythm"
TR = RHYTHM / "frequency/local/transfer"
P = run_path(str(TR / "prompt.py"))
M = run_path(str(HERE / "modes.py"))
RATES = run_path(str(RHYTHM / "clocks/read.py"))["RATES"]
D = P["D"]
PANEL = tuple(u for u in range(32) if u != 11)
PLAN = "0e0feed189e0f7555cf47fc4931d307c5250d5ac5f49ae7868bf0a098eac1f2d"
BASES = ((), (2, 10), (34, 37))
NEW = [p + (v,) for p in BASES[1:] for v in range(38)]


def originals():
    _, slots, h, lane, _, _ = next(r for r in P["T"]["cases"]() if r[0] == 1744)
    return slots, h, lane


def replay(initial, prep):
    slots, h, lane = initial
    return P["replay"](h, slots, lane, 300, prep, (), total=600)[1]


def cut(pages):
    # Only the registered prefixes are handed to the forecaster.
    out = {}
    for u in PANEL:
        need = 17 * RATES[u]
        b = bytes.fromhex(pages[str(u)])
        for j, x in enumerate(b, 1):
            need -= x < 251
            if not need:
                out[u] = b[:j]
                break
    assert set(out) == set(PANEL)
    return out


def groups(u, w):
    """Associate incoming and outgoing postings to the same response."""
    if u in (0, 1):
        # At 0 complete the intake crossing two. Any earlier issue is outside.
        i = 0
        if u == 0:
            credits = 0
            while w[i] >= 251 or credits < 2:
                credits += w[i] >= 251
                i += 1
        index = [None] * i
        extra = 300 + sum(1 if b >= 251 else -1 for b in w[:i])
        j = 0
        while i < len(w):
            assert extra >= 3
            k = min(3, len(w) - i)
            assert all(x < 251 for x in w[i : i + k])
            index.extend([(u, j)] * k)
            extra -= k
            assert extra > 0
            j += 1
            i += k
            while i < len(w) and w[i] >= 251:
                extra += 1
                index.append(None)
                i += 1
        # More than enough to finish 134 full trios, even without new income.
        assert extra >= 3 * 134 - sum(x is not None for x in index)
        return index
    index = []
    i = 0
    while i < len(w):
        a = i
        while i < len(w) and w[i] >= 251:
            i += 1
        size = i - a
        assert 1 <= size <= 3
        end = min(len(w), i + size)
        assert all(x < 251 for x in w[i:end])
        index.extend([(u, a)] * (end - a))
        i = end
    return index


def bounds(edges, anchor):
    dist = {anchor: 0}
    queue = deque([anchor])
    while queue:
        u = queue.popleft()
        for v, step in edges[u]:
            value = dist[u] + step
            if value > dist.get(v, -(10**6)):
                assert abs(value) < 10**5
                dist[v] = value
                queue.append(v)
    return dist


def forecast(prefix, slots):
    assert set(prefix) == set(PANEL)
    sent = defaultdict(list)
    got = defaultdict(list)
    lower, upper = defaultdict(list), defaultdict(list)

    def before(i, j, d):
        lower[i].append((j, d))
        upper[j].append((i, d))

    for u, w in prefix.items():
        assert all(248 <= x <= 253 for x in w)
        nodes = groups(u, w)
        previous = None
        for x, node in zip(w, nodes, strict=True):
            if x < 251:
                sent[u, D[u][x - 248]].append(node)
            else:
                got[slots[u][x - 251], u].append(node)
            if node is None or previous == node:
                continue
            if previous is not None:
                before(previous, node, 2)
                if u in (0, 1):
                    before(node, previous, -2)
            previous = node
    anchor = sent[0, 11][105]
    assert anchor is not None
    for pair, ss in sent.items():
        for a, b in zip(ss, got[pair]):
            if a is not None and b is not None:
                before(a, b, 1)
                before(b, a, -1)
    lo, hi = bounds(lower, anchor), bounds(upper, anchor)
    assert all(lo[v] <= -hi[v] for v in lo.keys() & hi.keys())
    out = []
    for u in (14, 18):
        dates = [
            lo[v] if v in lo and v in hi and lo[v] == -hi[v] else None
            for v in sent[u, 11]
        ]
        left = max(
            (i for i, x in enumerate(dates) if x is not None and x < 0), default=-1
        )
        right = next(
            (i for i, x in enumerate(dates) if x is not None and x >= 14), len(dates)
        )
        if left < 0 or right == len(dates) or None in dates[left:right]:
            return None
        window = dates[left + 1 : right]
        assert all(x in range(0, 14, 2) for x in window)
        assert len(set(window)) == len(window)
        out.append(tuple(int(x in window) for x in range(0, 14, 2)))
    return (*out, tuple(1 + a + b for a, b in zip(*out)))


def measured(g, n):
    edges = g.got[11][0][7 * n : 7 * n + 8]
    j = [bisect_left(g.ticks[11], x) for x in edges]
    gaps = tuple(y - x for x, y in zip(j, j[1:]))
    return (*(M["count"](g, (0, 11, u), n) for u in (14, 18)), gaps)


def examples():
    seed = originals()
    rows = []
    for p in BASES[:2]:
        pages = replay(seed, p)
        ans = forecast(cut(pages), seed[0])
        assert ans == measured(P["L"]["Books"](seed[0], pages), 18)
        rows.append(
            dict(
                prep=list(p),
                from14=list(ans[0]),
                from18=list(ans[1]),
                gaps=list(ans[2]),
            )
        )
    return rows


def cone(panel, prefix, slots, last=126):
    """Only the payment closing the requested prefix and its predecessors."""
    assert set(panel) == set(PANEL)

    def issue(u, v, j):
        key = 248 + D[u].index(v)
        pos = -1
        for _ in range(j):
            pos = panel[u].index(key, pos + 1)
        return pos + 1

    latest = {u: 0 for u in PANEL}
    latest[0] = issue(0, 11, last)
    todo = deque([0])
    while todo:
        u = todo.popleft()
        for j, v in enumerate(slots[u]):
            if v not in latest:
                continue
            k = panel[u].count(251 + j, 0, latest[u])
            if k and (i := issue(v, u, k)) > latest[v]:
                latest[v] = i
                todo.append(v)
    clipped = {}
    for u, w in prefix.items():
        part = w[: latest[u]]
        assert part and part[-1] < 251
        clipped[u] = part
    return clipped


def grade(slots, pages):
    prefix = cut(pages)
    ans = forecast(prefix, slots)
    panel = {u: bytes.fromhex(pages[str(u)]) for u in PANEL}
    strict = forecast(cone(panel, prefix, slots), slots)
    assert strict == ans and ans is not None
    g = P["L"]["Books"](slots, pages)
    actual = measured(g, 18)
    end = g.got[11][0][126]
    start = g.ticks[11][bisect_left(g.ticks[11], end) - 1]
    prior = g.front(11, start, False)
    late = tuple(u for u, w in prefix.items() if len(w) > prior[u])
    return ans, measured(g, 15), actual, late, g


def survey():
    seed = originals()
    blank, ua, vb = M["pilot"]()
    sites = M["inputs"] + M["targets"]
    total = Counter()
    hits = Counter()
    distinct = set()
    for p in (
        [()]
        + [(v,) for v in range(38)]
        + list(combinations_with_replacement(range(38), 2))
    ):
        ans, early, target, late, g = grade(seed[0], replay(seed, p))
        total[ans is None, ans == early, ans == target, bool(late)] += 1
        assert ans == early == target
        distinct.add(target)

        def compare(n):
            return tuple(M["delta"](M["count"](g, s, n), blank[s]) for s in sites)

        if p in BASES[:2]:
            assert compare(15) == compare(18) == (M["zero"],) * 5
        _, _, u, v, _ = compare(15)
        if u in (M["zero"], ua) and v in (M["zero"], vb):
            left, right, _, _, w = compare(18)
            correct = (
                M["plus"](M["shift"](u, -2), M["shift"](v, -3)) == left
                and M["shift"](M["plus"](u, v), 1) == right
                and M["plus"](v, M["shift"](v, 3)) == w
            )
            hits[correct] += 1
    assert len(distinct) == 102 and hits == {False: 50, True: 12}
    assert total == {(False, True, True, False): 477, (False, True, True, True): 303}
    print("Originals", total, len(distinct), hits)


def jobs():
    return [(p, False) for p in NEW + list(BASES[:2])] + [(p, True) for p in BASES[:2]]


def acquire():
    lab = run_path(str(TR / "acquire.py"))
    A, L = lab["A"], lab["LAB"]
    records = []
    for flip in (False, True):
        base = L["Settlement"](
            L["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cold = A["since"](base, [0] * 38)
        panel = []
        for prep, changed in jobs():
            bank = L["reserve"](
                base, list(prep) + [0, 1] * 300 + [32] * 2 + [18] * changed
            )
            setup = []
            for u in prep:
                start = A["cut"](bank)
                L["advance_reserved"](bank, [u])
                assert bank.settled
                setup.append(A["since"](bank, start))
            start = A["cut"](bank)
            initial = bank.credit.copy()
            L["advance_reserved"](bank, [1] * 300, limit=0)
            admissions = {0: (2, 300), 32: (54, 2)}
            if changed:
                admissions[18] = (212, 1)
            marks = {}
            while admissions:
                assert not bank.settled
                L["advance_reserved"](bank, limit=1)
                for u, (when, n) in list(admissions.items()):
                    if bank.credit[u] - initial[u] >= when:
                        marks[str(u)] = [
                            int(bank.credit[u] - initial[u]),
                            int(bank.credit[u] + bank.debit[u] - start[u]),
                        ]
                        L["advance_reserved"](bank, {u: n}, limit=0)
                        del admissions[u]
            L["advance_reserved"](bank)
            assert bank.settled and not bank.remaining
            panel.append([prep, changed, setup, marks, A["since"](bank, start)])
        print("Native priority", flip, len(panel), flush=True)
        records.append([flip, cold, panel])
    return json.dumps(records, separators=(",", ":"), sort_keys=True).encode()


RAW = "1d650ca27dd7bea43d9643b377d592826d1329ac280720bbfa5e4d4e3a92efda"


def check():
    raw = decompress((HERE / "pilot.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    for (flip, cold, panel), expect in zip(json.loads(raw), (False, True), strict=True):
        assert flip == expect
        slots, h, lane = P["X"]["initial"](1744, flip, cold)
        references = {}
        outcomes = Counter()
        seen = set()
        for (p, changed, setup, marks, pages), job in zip(panel, jobs(), strict=True):
            prep = tuple(p)
            assert (prep, changed) == job
            ans, early, target, late, g = grade(slots, pages)
            if changed:
                last, original = references[prep]
                assert cut(last) == cut(pages)
                assert ans == early == original
                assert all(a != b for a, b in zip(ans, target))
                assert marks["18"] == ([213, 424] if prep else [214, 425])
                pos = marks["18"][1]
                assert bytes.fromhex(last["18"])[:pos] == g.rows[18][:pos]
                print("Changed", prep, marks["18"], target[2])
                continue
            if prep in BASES[:2]:
                references[prep] = pages, target
            else:
                seen.add(target)
                outcomes[bool(late)] += 1
            assert ans == early == target
            assert P["replay"](h, slots, lane, 300, prep, (), total=600, finish=True)[
                :2
            ] == [setup, pages]
        print("Held", flip, len(seen), outcomes)
        assert len(seen) == 29 and outcomes == {False: 65, True: 11}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Optional --native repeats the paid tests.")
    assert sha256((HERE / "PILOT_PLAN.md").read_bytes()).hexdigest() == PLAN
    if sys.argv[1:]:
        assert acquire() == decompress((HERE / "pilot.json.gz").read_bytes())
    check()
    survey()
