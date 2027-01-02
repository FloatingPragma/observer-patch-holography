"""Date W's issues without D. Compare D's reported gaps only afterwards."""

from collections import Counter, defaultdict
from heapq import heappop, heappush
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
ORD = run_path(str(HERE / "ordinal.py"))
M = ORD["M"]
A, Q = M["A"], M["Q"]
T = run_path(str(HERE.parent / "timing.py"))


def prepare(layouts):
    raw = Q["load"]()
    refs = {}
    for n, scan, key, start, marks in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        row = raw[f"{n}/{scan}"][key]
        books, _ = Q["validate_release"](chart, rings, key, row)
        for k, (lengths, _) in enumerate(marks, 1):
            prefix = M["R"]["T"]["CHECK"](chart, books, lengths, readers[1], k)
            refs[n, scan, key, k] = {
                a: (op, [t for t in row[0] if a in t[:2]], prefix[a], books[a])
                for a, op in zip(sorted(chart), start, strict=True)
            }
    models = {}
    for n, (_, readers, rings, chart, _) in layouts.items():
        blank, _ = Q["validate_release"](chart, rings, "---", raw[f"{n}/0"]["---"])
        models[n] = T["T"]["calibrate"](chart, readers, blank)
    return refs, models


def graph(chart, pages, model):
    # No crossing of the cut by a passage. A shared departure cancels one wait.
    _, passage, tie, _ = model
    ledgers = {a: T["journal"](p) for a, p in pages.items()}
    path = defaultdict(list)

    def add(x, y, dt, sender):
        path[x].append((y, dt, sender))
        path[y].append((x, -dt, sender))

    for a, (slots, groups) in ledgers.items():
        seen = defaultdict(list)
        for door, b in enumerate(chart[a][0]):
            if b not in pages:
                continue
            incoming = ledgers[b][0][3 + chart[b][1].index(a)]
            for (i, p), (j, q) in zip(slots[door], incoming, strict=True):
                assert p == q
                if not i:
                    continue
                payers = tuple(
                    sorted(chart[a][1][door_in] for door_in in groups[i - 1])
                )
                if passage(a, payers, b):
                    add((a, i), (b, j), 1, a)
                for c, m in seen[i]:
                    if tie(a, b, c):
                        add((b, j), (c, m), 0, a)
                seen[i].append((b, j))
    return ledgers, path


def short_route(path, start, end, v, y, left):
    # The first step traces V's payment to W back to the intake at V.
    possible = {start}
    for node, step in ((v, -1), (y, 1), (left, 1), (y, 1), (v, 1), (end[0], 1)):
        possible = {
            b for a in possible for b, dt, _ in path[a] if b[0] == node and dt == step
        }
    assert end in possible


def measure(path, start, end, omit=None, stops=None):
    # A common-departure comparison uses two actual payments.
    queue = [(0, start)]
    dates = {start: 0}
    done = set()
    while queue:
        length, x = heappop(queue)
        if x in done:
            continue
        done.add(x)
        if x == end:
            assert dates[x] == 4
            return length
        for y, dt, sender in path[x]:
            if sender == omit:
                continue
            if stops and dt and (x if dt > 0 else y)[1] > stops[sender]:
                continue
            assert dates.setdefault(y, dates[x] + dt) == dates[x] + dt
            if y not in done:
                heappush(queue, (length + (1 if dt else 2), y))
    return 0


def compare_receiver(pairs, layouts):
    # D's page enters only now. Check ordinal matching and the two gap vectors.
    for (n, _, key, _, delay), pair in pairs.items():
        _, _, rings, chart, _ = layouts[n]
        d, w, _, _ = A["roles"](rings)
        h = 5 - {"-": 0, "f": 1, "o": 1, "b": 2}[key[1]] + delay
        gaps = []
        for hist in pair.values():
            page = M["word"](hist, d)
            sent = [x // 8 for x in M["word"](hist, w) if x % 8 == chart[w][0].index(d)]
            got = [x // 8 for x in page if x % 8 == 3 + chart[d][1].index(w)]
            assert sent == got
            x, y, z = ORD["inspect"](page, chart[d][1], w)[h - 2 : h + 1]
            gaps.append((x[0], y[0], z[0], y[2] - x[2], z[2] - y[2]))
        i, j, k, a, b = min(gaps)
        g = 8 if n == 202 else 7
        assert (j - i, k - j, a, b) == (6, g, 1, 2)
        assert max(gaps) == (i, i + g, k, 2, 2)


def check():
    layouts = {n: Q["LAB"]["layout"](n) for n in (5, 202)}
    refs, models = prepare(layouts)
    pairs = defaultdict(dict)
    for n, s, key, k, delay, hist in ORD["samples"]():
        pairs[n, s, key[:2], k, delay][key[2]] = hist
    routes = Counter()
    less = Counter()
    counts = Counter()
    controls = Counter()
    for (n, s, key, k, delay), pair in pairs.items():
        _, _, rings, chart, _ = layouts[n]
        d, w, left, right = A["roles"](rings)
        v = rings[0][4]
        h = 5 - {"-": 0, "f": 1, "o": 1, "b": 2}[key[1]] + delay
        local = {w, v, *chart[w][0], *chart[v][0]} - {d}
        assert len(local) == 5
        versions = []
        for t in "fo":
            ref = refs[n, s, key + t, k]
            pages = {a: M["word"](pair[t], a) for a in chart if a not in (d, right)}
            versions.append({a: (ref[a], pages[a]) for a in local})
            for a, p in pages.items():
                cut = ref[a][-2]
                assert not (cut and cut[-1] % 8 >= 3 and p[0] % 8 >= 3)
            for start in range(0, 54, 6):
                for a in (w, v):
                    assert sorted(x % 8 for x in pages[a][start : start + 6]) == list(
                        range(6)
                    )
                assert pages[w][start + 5] % 8 == chart[w][0].index(d)
            ledgers, path = graph(chart, pages, models[n])
            slots, groups = ledgers[w]
            assert [i for i, _ in slots[chart[w][0].index(d)][:9]] == list(
                range(2, 19, 2)
            )
            assert [i for i, _ in slots[3 + chart[w][1].index(v)][:9]] == list(
                range(2, 19, 2)
            )
            for j in range(h - 1, h + 2):
                assert groups[2 * j - 1] == (chart[w][1].index(v),)
                assert sum(i == 2 * j for jobs in slots[:3] for i, _ in jobs) == 1
            # All these suffixes start from the identical pre-intervention book on their own control.
            stops = {
                a: T["common"](p, ref[a][-1][len(ref[a][-2]) :])
                for a, p in pages.items()
            }
            for j in (h - 1, h):
                u, y = (w, 2 * j), (w, 2 * j + 2)
                length = measure(path, u, y)
                routes[n, j - h, length] += 1
                if length == 6:
                    short_route(path, u, y, v, rings[0][5], left)
                less[
                    n,
                    j - h,
                    bool(measure(path, u, y, left)),
                    bool(measure(path, u, y, left, stops)),
                ] += 1
        assert versions[0] == versions[1]
        counts[n] += 1
    assert counts == {202: 240, 5: 144}
    assert routes == {
        (5, -1, 6): 288,
        (5, 0, 6): 288,
        (202, -1, 10): 240,
        (202, -1, 18): 240,
        (202, 0, 6): 240,
        (202, 0, 10): 240,
    }
    assert less == {
        (202, -1, False, False): 480,
        (202, 0, False, False): 480,
        (5, -1, False, False): 250,
        (5, -1, True, False): 38,
        (5, 0, False, False): 138,
        (5, 0, True, False): 150,
    }
    print(
        "Pairs, shortest payment counts, paths without either grant sender",
        counts,
        routes,
        less,
    )
    compare_receiver(pairs, layouts)
    for n, s, key, k, trials in M["load"]("FILE", M["FIRST"]):
        _, _, rings, chart, _ = layouts[n]
        _, w, _, _ = A["roles"](rings)
        pages = [M["word"](trial, w)[:54] for trial in trials]
        assert all(len(p) == 54 for p in pages)
        controls[n, tuple(p == pages[-1] for p in pages[:-1])] += 1
    assert controls == {
        (202, (False, True, False)): 192,
        (5, (False, True, False)): 64,
        (5, (False, False, False)): 64,
    }
    print("First 54 entries retained with neither, left, right", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
