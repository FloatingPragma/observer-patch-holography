"""Recover the two marked dates from other payments. See DISPATCH_CLOCK.md."""

from collections import Counter, defaultdict
from hashlib import sha256
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "twin_return.py"))
LONG = run_path(str(HERE / "listener.py"))
K, L, R = T["K"], T["L"], T["R"]
X, Y, D, S = 4433, 4437, 4646, 4865
A, B, C = T["T"]["INNER"]
PATHS = ((S, D), (D, X), (D, Y), (X, L), (Y, R))
OUTSIDE = ((X, L), (Y, R))
PILOT = "pilot"


def add(*rows):
    out = defaultdict(int)
    for r in rows:
        for k, v in r.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def scale(row, n=-1):
    return {k: n * v for k, v in row.items()}


class Comparison:
    """Sparse exact elimination. A missing pivot is an unconstrained variable."""

    def __init__(self):
        self.basis = {}

    def reduce(self, row):
        r = row.copy()
        while True:
            key = next((k for k in r if k in self.basis), None)
            if key is None:
                return r
            c = r[key]
            for k, v in self.basis[key].items():
                r[k] = r.get(k, 0) - c * v
                if not r[k]:
                    del r[k]

    def require(self, row):
        r = self.reduce(row)
        if not r:
            return
        pivot = next((k for k in r if k != PILOT and k[0] != "leg"), None)
        if pivot is None:
            pivot = next((k for k in r if k != PILOT), None)
        if pivot is None:
            raise ValueError("incompatible clocks")
        self.basis[pivot] = scale(r, Fraction(1, r[pivot]))

    def date(self, row):
        r = self.reduce(row)
        if set(r) - {PILOT}:
            return None
        return r.get(PILOT, 0)


def leg(u, v):
    return {("leg", u, v): 1}


def clock(arm, u, j):
    return {PILOT: j} if u in (L, R) else {(arm, u, j): 1}


def keep(arm, u, j):
    if j <= 8:
        return True
    if u == L:
        return j in (12, 16, 18) or (j == 11 and B not in arm)
    return (
        j in (15, 17)
        or (j == 13 and B not in arm)
        or (j == 9 and bool(arm))
        or (j == 11 and B in arm and len(arm) > 1)
    )


def station_set(links):
    use = {L, R, X, Y, D, S}
    for _ in range(2):
        use.update({v for u in use for v in links[u] if v in links and v != K})
    return use


def signed(graph, w):
    links, slots, _ = graph
    return {
        u: [-links[u][b % 8] if b % 8 < 3 else slots[u][b % 8 - 3] for b in row]
        for u, row in w.items()
    }


def extract(arm, links, book, w):
    """Match by directed ordinal. Only the two senders read labels for the targets."""
    use = station_set(links)
    targets = {}
    sent = {}
    received = {}
    for u in sorted(use):
        row = book.get(u, [])
        outs, ins = Counter(), Counter()
        if u in (L, R):
            # Stop using incoming contact identities after the first eight groups.
            for j, block in enumerate(T["intake"](row)[:8], 1):
                assert sum(row[i - 1] == K for i in block) == 1
                for i in block:
                    v = row[i - 1]
                    ins[v] += 1
                    received[v, u, ins[v]] = j
            # Remaining input is an outgoing list dated by K, no return labels.
            pilots = 0
            for v in row:
                if v == K:
                    pilots += 1
                if v < 0:
                    outs[-v] += 1
                    if keep(arm, u, pilots):
                        sent[u, -v, outs[-v]] = pilots
            continue
        # Workers off the pilot start with at most one. Use only closed groups.
        groups = T["intake"](row)
        for j, block in enumerate(groups, 1):
            if block[-1] == len(row):
                break
            for i in block:
                v = row[i - 1]
                ins[v] += 1
                # The first retained payment can wait for another one.
                if j > 1 or i == block[-1]:
                    received[v, u, ins[v]] = j
            end = groups[j][0] - 1 if j < len(groups) else len(row)
            for i in range(block[-1] + 1, end + 1):
                v = -row[i - 1]
                assert v > 0
                outs[v] += 1
                sent[u, v, outs[v]] = j
                if (u, v) in PATHS:
                    for bit in (8, 16):
                        if w[u][i - 1] >> 3 & bit:
                            targets.setdefault((u, v, bit), j)
    edges = [
        (u, sent[u, v, i], v, j)
        for (u, v, i), j in received.items()
        if (u, v, i) in sent
    ]
    return edges, targets


def equations(arm, edges):
    for u, i, v, j in edges:
        yield add(clock(arm, u, i), leg(u, v), scale(clock(arm, v, j)))


def queries(arm, targets):
    def depart(u, v, bit):
        return clock(arm, u, targets[u, v, bit])

    dates = [add(depart(u, v, bit), leg(u, v)) for u, v in OUTSIDE for bit in (8, 16)]
    gaps = [add(depart(u, v, 16), scale(depart(u, v, 8))) for u, v in PATHS]
    return dates, gaps


def read(graph, w):
    book = signed(graph, w)
    return [
        T["first_direct"](v, u, w, book, bit)[0] for u, v in OUTSIDE for bit in (8, 16)
    ]


def waits(arm, tg):
    shifts = []
    for x, u in OUTSIDE:
        for bit in (8, 16):
            shifts += [
                add(
                    clock(arm, D, tg[D, x, bit]),
                    scale(clock(arm, S, tg[S, D, bit])),
                    scale(leg(S, D)),
                ),
                add(
                    clock(arm, x, tg[x, u, bit]),
                    scale(clock(arm, D, tg[D, x, bit])),
                    scale(leg(D, x)),
                ),
            ]
    return shifts


def witness(graph, book):
    """Exhibit one consistent pilot dating, independent of the elimination proof."""
    pred, order = T["G"]["P"]["ORIG"]["GRAPH"](book)
    date = {}
    issues = 0
    for e in order:
        u, i = e
        v = book[u][i - 1]
        if v > 0:
            date[e] = date[pred[e][-1]] + 1  # doubled units
            if u == K:
                assert issues % 3 == 0 and date[e] == 2 * (issues // 3) + 1
            elif i > 1 and book[u][i - 2] > 0:
                # Only an initial empty seat can retain without an intervening issue.
                if any(a < 0 for a in book[u][: i - 1]):
                    assert date[e] == date[u, i - 1]
        elif u == K:
            date[e] = 2 * (issues // 3) + 1
            issues += 1
        else:
            date[e] = date[u, i - 1]
        if i > 1:
            assert date[e] >= date[u, i - 1]
    for u in (L, R):
        for j, block in enumerate(T["intake"](book[u]), 1):
            assert all(date[u, i] == 2 * j for i in block)
    return date


def verify_path(graph, w):
    book = signed(graph, w)
    for x, u in OUTSIDE:
        for bit in (8, 16):
            assert (
                next(
                    v
                    for v, b in zip(book[x], w[x], strict=True)
                    if v > 0 and b >> 3 & bit
                )
                == D
            )


def panel(graph, trials, budget):
    comparison, control = Comparison(), Comparison()
    checks = {}
    for n, arm, posts in trials:
        if n != budget:
            continue
        a = tuple(arm)
        assert a not in checks
        w = T["B"]["unpack"](posts)
        edges, targets = extract(a, graph[0], signed(graph, w), w)
        for row in equations(a, edges):
            comparison.require(row)
        for row in equations(a, [e for e in edges if e[:2] != (R, 9)]):
            control.require(row)
        checks[a] = w, targets
    assert len(checks) == 8
    # A closed circuit is a comparison even with one-way times undetermined.
    for u, v in PATHS:
        assert comparison.date(leg(u, v)) is comparison.date(leg(v, u)) is None
        assert comparison.date(add(leg(u, v), leg(v, u))) == 1
    ambiguous = set()
    for a, (w, targets) in checks.items():
        dates, gaps = queries(a, targets)
        prediction = [comparison.date(q) for q in dates]
        ambiguous.update((a, i) for i, q in enumerate(dates) if control.date(q) is None)
        # Only now compare to actual receipts. No target date is a retained
        # outgoing stamp at its listener on that trial.
        assert all(
            not keep(a, u, t) for t, u in zip(prediction, (L, L, R, R), strict=True)
        )
        assert prediction == read(graph, w)
        witness(graph, signed(graph, w))
        if B in a:
            continue
        verify_path(graph, w)
        lengths = [comparison.date(q) for q in gaps]
        handling = [comparison.date(q) for q in waits(a, targets)]
        if not a:
            assert lengths == [5, 4, 8, 4, 9] and handling == [1, 0, 0, 0, 0, 0, 3, 1]
        elif a == (A,):
            assert lengths == [4, 3, 4, 4, 3] and handling == [1, 0, 0, 1, 0, 2, 0, 1]
        else:
            assert lengths == [4, 4, 4, 5, 4] and handling == [0, 0, 0, 1, 0, 1, 0, 1]
        for i in (0, 4):
            early, late = sum(handling[i : i + 2]), sum(handling[i + 2 : i + 4])
            j = i // 2
            assert prediction[j + 1] - prediction[j] + early - late == lengths[0]
    expected = {((C,), 2), ((A, C), 2)}
    if graph[2]:
        expected.add(((A,), 2))
    assert ambiguous == expected
    return comparison


def transfer(graph, comp, trials):
    """No fitting of contacts. New pivots can only be new group dates."""
    counts = Counter()
    for n, group, posts in trials:
        a = tuple(x for x in group if x in (A, B, C))
        if len(group) == len(a):
            continue
        assert n == 48
        b = ("extra", *group)
        w = T["B"]["unpack"](posts)
        book = signed(graph, w)
        edges, targets = extract(a, graph[0], book, w)
        exam = Comparison()
        exam.basis = comp.basis.copy()
        for row in equations(b, edges):
            exam.require(row)
        assert all(k in comp.basis or k[0] == b for k in exam.basis)
        for u, v in OUTSIDE:
            for bit in (8, 16):
                if (u, v, bit) not in targets:
                    assert (u, v, bit, a) == (Y, R, 16, ())
                    assert not any(
                        p == u and m >> 3 & bit
                        for p, m in zip(book[v], w[v], strict=True)
                    )
                    counts["absent"] += 1
                    continue
                q = add(clock(b, u, targets[u, v, bit]), leg(u, v))
                d = exam.date(q)
                assert d is not None and not keep(a, v, d)
                assert d == T["first_direct"](v, u, w, book, bit)[0]
                counts["matched"] += 1
        witness(graph, book)
    assert counts == {"matched": 217, "absent": 7}


AUX = run_path(str(HERE / "acquire_dispatch_clock.py"))
DIGEST = "f3760652d079bc2dd353f909b3b5b57b5769b1722fc10becfd5c882b54dcf75c"


def compare(old, new, graph):
    def pre(batches):
        w = defaultdict(bytes)
        for posts in batches:
            for u, row in T["B"]["unpack"](posts).items():
                w[u] += row
        return {u: bytes(x % 8 for x in row) for u, row in w.items()}

    left, right = pre(old[4]), pre(new[4])
    assert left.keys() == right.keys()
    assert all(Counter(row) == Counter(right[u]) for u, row in left.items())
    changed = {u for u in left if left[u] != right[u]}

    def final(u, word):
        return tuple(x for x in word[u] if x >= 3)[-2:]

    tail = {u for u in left if final(u, left) != final(u, right)}
    assert len(changed) == 347 and len(tail) == 76 - int(old[2])
    assert changed.isdisjoint(station_set(graph[0]))
    for n, arm, posts in new[5]:
        before = next(p for m, a, p in old[5] if a == arm and m == n)
        assert before == posts
        active = set(T["B"]["unpack"](posts))
        assert tail.isdisjoint(active) and len(changed & active) in (32, 33)


LOCAL_DIGEST = "5801476737821bdecc0f66774bafa81deea7b45313524c8ce61b795808c6f395"


def new_runs(graph, reference, old, reordered, local):
    # Independent payment replay from the original preparation, including every
    # pre-launch purchase. One record under each traversal is stored only once.
    _, links, hand, _, loads, menu, _ = LONG["A"]["R"]["A"]["load"]()
    slots = graph[1]
    assert links == graph[0]
    compare(old, reordered, graph)
    assert local[:5] == old[:5] and reordered[:4] == old[:4]
    assert [(n, a) for n, a, _ in reordered[-1]] == [
        (n, a) for n, a, _ in old[5] if n == 60
    ]
    assert [tuple(run[1]) for run in local[5]] == list(AUX["PAIRS"])
    assert sha256((HERE / "DISPATCH_PLAN.md").read_bytes()).hexdigest() == AUX["PLAN"]
    for extra, archive in [(False, reordered), (True, local)]:
        bits = dict(zip(archive[3], (1, 2, 4, 8, 16), strict=True))
        initial = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        grants = (
            [menu["low"]] + [Counter(g) for g in LONG["A"]["R"]["common"]()]
            if extra
            else [{v: 1} for v in AUX["reorder"](menu)]
        )
        for g, p in zip(grants, archive[4], strict=True):
            _, _, lane = LONG["replay"](links, slots, initial, g, p, lane)
        assert all(initial[u][2] & 24 == bits.get(u, 0) & 24 for u in links)
        same = {}
        for n, arm, posts, *pre in archive[5]:
            state = {u: x.copy() for u, x in initial.items()}
            a = tuple(arm)
            assert n == 60
            if extra:
                payers = []
                start = lane
                for u, p in zip(arm, pre[0], strict=True):
                    paid, _, start = LONG["replay"](
                        links, slots, state, {u: 1}, p, start
                    )
                    payers.extend(v for v in signed(graph, paid).get(R, []) if v > 0)
                assert payers[-2:] == (
                    [4025, Y] if arm[0] in (4025, 4021) else [Y, 4025]
                )
                assert posts == same.setdefault(tuple(sorted(arm)), posts)
            else:
                for u in arm:
                    assert state[u][0] == 0
                    state[u][0] = 1
            w, _, _ = LONG["replay"](links, slots, state, {K: n}, posts, 1, 40)
            book = signed(graph, w)
            edges, tg = extract(() if extra else a, links, book, w)
            if extra:
                # Same reduced input for both pairs. Retain neither the answers
                # nor outgoing payments with the same stamp at that listener.
                edges = [
                    (u, i, v, j)
                    for u, i, v, j in edges
                    if not (
                        (v in (L, R) and j > 6)
                        or (u == L and i == 8)
                        or (u == R and i in (7, 15))
                    )
                ]
            label = ("new", *arm)
            exam = Comparison()
            exam.basis = reference.basis.copy()
            for row in equations(
                label, [e for e in edges if not extra or 3822 not in (e[0], e[2])]
            ):
                exam.require(row)
            assert all(k in reference.basis or k[0] == label for k in exam.basis)
            dates, gaps = queries(label, tg)
            predicted = [exam.date(q) for q in dates]
            if not extra and B not in a:
                assert [exam.date(q) for q in gaps + waits(label, tg)] == [
                    reference.date(q) for q in queries(a, tg)[1] + waits(a, tg)
                ]
            if extra:
                assert all(
                    not any(
                        (u == listener and i == d) or (v == listener and j == d)
                        for u, i, v, j in edges
                    )
                    for d, listener in zip(predicted, (L, L, R, R), strict=True)
                )
            assert predicted == read(graph, w)
            witness(graph, book)
            if not extra:
                continue
            assert predicted == ([9, 14, 9, 15] if Y in a else [8, 13, 7, 16])
            assert [exam.date(q) for q in gaps] == (
                [4, 4, 5, 5, 6] if Y in a else [5, 4, 8, 5, 9]
            )
            # Reveal the independent circuit after the arrival calculation.
            trip = add(leg(3822, 4021), leg(4021, 3822))
            assert reference.date(trip) is None
            for row in equations(label, edges):
                exam.require(row)
            if Y not in a:
                assert exam.date(trip) == 1


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = T["B"]["data"](LONG["A"]["FILE"], LONG["DIGEST"])
    small = T["B"]["data"](T["T"]["FILE"], T["DIGEST"])
    reordered = T["B"]["data"](AUX["FILE"], DIGEST)
    local = T["B"]["data"](AUX["LOCAL"], LOCAL_DIGEST)
    for rev, graph, _, _ in T["B"]["preparations"]():
        assert len(station_set(graph[0])) == 22
        for budget in (60, 72):
            comparison = panel(graph, raw[int(rev)][5], budget)
            if budget == 60:
                transfer(graph, comparison, small[int(rev)][5][:64])
                new_runs(
                    graph,
                    comparison,
                    raw[int(rev)],
                    reordered[int(rev)],
                    local[int(rev)],
                )
            print("reversed", rev, "budget", budget, "32 recovered dates")
    print("Both priorities, 217 recovered short dates each, 7 outside each window.")


if __name__ == "__main__":
    check()
