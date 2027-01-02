"""Transfer a calibration from six constant-phase controls. Check four return routes."""

from collections import Counter, defaultdict, deque
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "check.py"))
Q = run_path(str(HERE.parents[2] / "pulse_rates.py"))
EQS, A, P = Q["DOOR"], Q["ARRIVAL"], B["P"]
U, C, X, H, V, Y, D = (B[k] for k in "UCXHVYD")
ROUTES = (
    (U, C, X, H, X, C, U),
    (U, C, D, Y, D, C, U),
    (U, C, X, H, V, Y, D, C, U),
    (U, C, D, Y, V, H, X, C, U),
)
TRAIN = (0, 3, 4, 5, 6, 7)


def train(chart, at, panel, trials):
    labels, piv = {}, {}
    # Eliminate the local intake dates separately, then share only durations.
    paths = []
    total = 0
    for i in TRAIN:
        sent, got, n, _ = A["ledger"](chart, trials[i], panel, 80)
        e = A["matched"](sent, got)
        total += len(e)
        initial = Q["returns"](at, e, n)
        local, eqs, adj = EQS["system"](e, n)
        assert Q["ordered"]((local, eqs, adj, initial), {}) == [4096] * len(initial)
        paths.extend(initial)
        relabel = {j: labels.setdefault(k, len(labels)) for k, j in local.items()}
        for row in eqs.values():
            red = EQS["reduce"]({relabel[j]: v for j, v in row.items()}, piv)
            if red:
                piv[max(red)] = red
    assert (total, len(labels), len(piv)) in ((16973, 239, 147), (16971, 234, 140))
    print("Calibration", total, len(labels), len(piv))
    return labels, piv, paths[0]


def compare(cal, left, right):
    labels, piv, _ = cal
    return all(k in labels for k in left + right) and Q["equal"](
        labels, piv, left, right
    )


def links(cal, sent, heard, n):
    # These signed comparisons touch no U entry from P6 on.
    graph = defaultdict(list)
    for (x, y, _), (i, j) in A["matched"](sent, heard).items():
        if (x == U and i >= 11) or (y == U and j >= 11):
            continue
        terms = (("h", x, n[x, i]), ("f", x, y))
        if all(k in cal[0] for k in terms):
            graph[x, i].append(((y, j), terms, ()))
            graph[y, j].append(((x, i), (), terms))
    return graph


def duration(cal, graph, x, i, j):
    # A path need not be chronological. Backward edges subtract durations.
    start, end = (x, i), (x, j)
    todo = deque([(start, (), ())])
    seen = {start}
    while todo:
        v, p, m = todo.popleft()
        if v == end:
            return compare(cal, p, m + cal[2] * (j - i))
        for w, a, b in graph[v]:
            if w not in seen:
                seen.add(w)
                todo.append((w, p + a, m + b))
    return False


def route(cal, path, ledger, graph, start=11):
    sent, got, n, issue = ledger
    # Take the next issue to the specified neighbour. The last
    # ticket is known at C. Its arrival at U remains outside this ledger.
    j = start
    skipped = 0
    terms = ()
    delays = []
    for x, y in pairwise(path):
        k = j
        while (x, k, y) not in issue:
            k += 1
        if k > j and x != U:
            delays.append((x, j, k, duration(cal, graph, x, j, k)))
        skipped += k - j
        terms += (("f", x, y), ("h", x, n[x, k]))
        key = issue[x, k, y]
        if y != U:
            j, mark = got[key]
            assert mark == sent[key][1]
    hops = (len(path) - 1) // 2
    assert compare(cal, terms, cal[2] * hops)
    return key, start + hops + skipped, delays


def forecast(cal, chart, panel, trial, cut):
    # Withhold the rest of U's book from all four paths.
    seen = 0
    listening = False
    for pos, word in enumerate(trial[U]):
        if word % 8 >= 3:
            seen += int(not listening)
            listening = True
        else:
            listening = False
            if seen >= 11 and chart[U][0][word % 8] == C:
                break
    else:
        raise AssertionError("Missing issue to C")
    assert 11 <= seen <= 13
    ledger = A["ledger"](chart, trial, panel - {U}, cut)
    prefix = A["ledger"](chart, {U: trial[U][: pos + 1]}, {U})
    for target, source in zip(ledger, prefix, strict=True):
        assert target.keys().isdisjoint(source)
        target.update(source)
    graph = links(cal, *ledger[:3])
    return [route(cal, path, ledger, graph) + (ledger[0], seen) for path in ROUTES]


def witness(edges):
    # One common positive handling time and one positive flight time.
    # The existing ordering check leaves room for every unpaired intake.
    adj = defaultdict(list)
    for (x, y, _), (i, j) in edges.items():
        adj[x, i].append(((y, j), 0, 1, 1))
        adj[y, j].append(((x, i), 0, 1, -1))
    assert Q["ordered"](({0: 0, 1: 1}, {}, adj, []), {}) == []


def reveal(cal, chart, at, panel, trial, predictions):
    sent, got, n, _ = A["ledger"](chart, trial, panel, 42)
    edges = A["matched"](sent, got)
    witness(edges)
    # Each alternating clock return uses signatures covered by the controls.
    paths = Q["returns"](at, edges, n)
    assert len(paths) >= 21
    assert all(compare(cal, cal[2], z) for z in paths[:21])
    result = []
    for path, (key, estimate, probes, partial, started) in zip(
        ROUTES, predictions, strict=True
    ):
        assert all(proved for x, i, j, proved in probes)
        assert key[:2] == (C, U) and sent[key] == partial[key]
        intake, payload = got[key]
        assert payload == sent[key][1] and intake == estimate <= 22
        assert got[C, U, key[2] + 1][0] > intake
        result.append((intake, started + (len(path) - 1) // 2 == intake))
    return result


def memory(chart, trials):
    # If waiting can depend on the previous intake as well, the steady
    # controls have no measurement of U's response to this ordered pair.
    seen = {}
    for i, trial in enumerate(trials):
        end = 80 if i in TRAIN else 19
        n = A["ledger"](chart, trial, {U}, end)[2]
        seen[i] = [
            j
            for j in range(2 if i in TRAIN else 9, end + 1)
            if n[U, j - 1] == (B["PAYER"],) and n[U, j] == (65171,)
        ]
    assert {i: v for i, v in seen.items() if v} == {
        1: [12, 16],
        12: [12, 16],
        54: [10, 14, 18],
        71: [10, 14, 18],
        84: [10, 14, 18],
    }


def run():
    data = P["load"]()
    rows = B["load"](HERE.parent / "turns.json.gz", B["DIGEST"])
    for rev in (0, 1):
        prices = [
            (i, tuple(sum(t[2][0]) for t in sales))
            for a, b, i, sales in rows
            if a == rev and b == 0
        ]
        assert [i for i, pair in prices if pair == (6, 6)][:6] == list(TRAIN)
        chart, at = P["layout"](202, False)
        panel = {U}
        for _ in range(4):
            panel |= {v for w in panel for v in chart[w][0]}
        assert len(panel) == 31
        trials = list(P["trials"](data[f"202/{rev}/0"]))
        reverse = list(P["trials"](data[f"202/{rev}/1"]))
        assert len(trials) == len(reverse) == 96
        memory(chart, trials)
        cal = train(chart, at, panel, trials)
        results = [Counter() for _ in ROUTES]
        repeats = Counter()
        proofs = Counter()
        starts = Counter()
        for i, trial in enumerate(trials):
            full = forecast(cal, chart, panel, trial, 42)
            starts[full[0][4]] += 1
            short = forecast(cal, chart, panel, trial, 24)
            for r, (x, y) in enumerate(zip(full, short, strict=True)):
                assert x[:2] == y[:2]
                proofs[r] += all(v[-1] for v in y[2])
            answer = reveal(cal, chart, at, panel, trial, full)
            assert all(P["reverse_intakes"](trial[u]) == reverse[i][u] for u in panel)
            for r, (date, fast) in enumerate(answer):
                results[r][date] += 1
                repeats[r] += fast
        assert starts == {11: 40, 12: 54, 13: 2}
        assert proofs == {0: 96, 1: 92, 2: 92, 3: 92}
        assert repeats == {0: 0, 1: 0, 2: 19, 3: 21}
        assert results == [
            {15: 22, 16: 48, 17: 20, 18: 6},
            {15: 40, 16: 33, 17: 2, 18: 21},
            {15: 5, 16: 12, 17: 37, 18: 36, 20: 6},
            {15: 6, 16: 18, 17: 31, 18: 32, 20: 9},
        ]
        print("Panel", rev, results, repeats, proofs, starts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
