"""Finite checks for the theorems on local error correction in this folder.  Standard library only, fixed seeds.

Cells (i, j) of the n x n torus have the numbers i*n + j.  North is i+1, east is j+1.
The program tests statements that are proved in PROOFS.md.  It is no part of a proof."""
from fractions import Fraction
import itertools
import random

LIVE, IDLE, COPY0, COPY1, CANCEL, CANCEL2 = range(6)
HOLDING = (COPY0, COPY1, CANCEL2)


def torus(n):
    """Northern, eastern, southern and western neighbour of every cell."""
    return [((i + 1) % n * n + j, i * n + (j + 1) % n, (i - 1) % n * n + j, i * n + (j - 1) % n) for i in range(n) for j in range(n)]


def step(v, s, nb, x):
    """The six-state rule: memory of x after an update.  v are the bits and s the memories."""
    north, east, south, _ = nb[x]
    a = s[x]
    if a == LIVE:
        return LIVE if any(s[y] == LIVE and v[y] == v[x] for y in (north, east)) else CANCEL
    if a == IDLE:
        return COPY0 + v[north] if s[north] == LIVE else s[north] if s[north] in (COPY0, COPY1) else IDLE
    if a in (COPY0, COPY1):
        return CANCEL2 if s[north] in (CANCEL, CANCEL2) else a
    return a if s[south] in HOLDING else IDLE


def no_release(v, s, nb, x):
    """Control: a canceling cell does not wait for the cell to its south."""
    return IDLE if s[x] in (CANCEL, CANCEL2) else step(v, s, nb, x)


def reading(v, a):
    return v if a == LIVE else a - COPY0 if a in (COPY0, COPY1) else 0


def persistent(v, nb):
    """Remove cells without a remaining partner of the same bit to the north or east until nothing changes."""
    alive, todo = [True] * len(v), list(range(len(v)))
    while todo:
        x = todo.pop()
        if alive[x] and not any(alive[y] and v[y] == v[x] for y in nb[x][:2]):
            alive[x] = False
            todo += nb[x][2:]
    return alive


def predicted(v, nb):
    """The final memories according to Theorem 1."""
    alive, end = persistent(v, nb), []
    for x in range(len(v)):
        y = x if alive[x] else nb[x][0]
        while y != x and not alive[y]:
            y = nb[y][0]
        end.append(LIVE if alive[x] else COPY0 + v[y] if alive[y] else IDLE)
    return end


def final_readings(v, nb):
    return {reading(b, a) for b, a in zip(v, predicted(v, nb))}


def run(update, start, nb, rng, mode):
    """Random schedule until nothing changes.  mode 0: one cell, 1: a random set, 2: all cells.  Returns all histories."""
    m, hist, todo = list(start), [[a] for a in start], set(range(len(start)))
    while todo:
        pool = list(todo)
        cells = [rng.choice(pool)] if mode == 0 else [x for x in range(len(m)) if mode == 2 or rng.random() < .5]
        new = [(x, update(m, x)) for x in cells]
        todo -= {x for x, a in new if a == m[x]}
        for x, a in new:
            if a != m[x]:
                m[x] = a
                hist[x].append(a)
                todo |= {x, *nb[x]}
    return hist


# ---- Theorems 1 and 2 ------------------------------------------------------------------------------------------------------------
def every_order(v, nb, limit):
    """All choices of sets of cells from the start.  Returns the number of reachable states, or 0 if there are more than limit."""
    start, end = (LIVE,) * len(v), tuple(predicted(v, nb))
    seen, stack = {start}, [start]
    while stack:
        s = stack.pop()
        moves = [(x, a) for x in range(len(v)) for a in (step(v, s, nb, x),) if a != s[x]]
        assert moves or s == end
        for k in range(1, len(moves) + 1):
            for chosen in itertools.combinations(moves, k):
                t = list(s)
                for x, a in chosen:
                    t[x] = a
                t = tuple(t)
                if t not in seen:
                    if len(seen) == limit:
                        return 0
                    seen.add(t)
                    stack.append(t)
    return len(seen)


def many_changes(n):
    """The pattern and the order in the proof of Theorem 1 with 3n-1 changes of one cell."""
    nb, v = torus(n), [(i + j) % n % 2 for i in range(n) for j in range(n)]
    s, count = [LIVE] * n * n, [0] * n * n

    def update(cells):
        for x in cells:
            a = step(v, s, nb, x)
            count[x] += a != s[x]
            s[x] = a
    column = [i * n for i in range(n)]
    update([x for x in range(n * n) if (x // n + x % n) % n == 0] + [0, 0])
    for i in range(1, n):
        update([column[i]] + column[:i][::-1] + column[:i + 1] + (column[:i + 1][::-1] if i < n - 1 else []))
    update(list(range(n * n)) * (4 * n))
    assert s == predicted(v, nb)
    return max(count)


def returns(v, nb, rule):
    """Depth-first search: does some order of single updates return to an earlier state?"""
    start = (LIVE,) * len(v)
    path, done, stack = {start}, set(), [(start, iter(range(len(v))))]
    while stack:
        s, cells = stack[-1]
        for x in cells:
            t = s[:x] + (rule(v, s, nb, x),) + s[x + 1:]
            if t != s and t in path:
                return True
            if t != s and t not in done:
                path.add(t)
                stack.append((t, iter(range(len(v)))))
                break
        else:
            path.discard(s)
            done.add(s)
            stack.pop()
    return False


# ---- Theorem 4 and Proposition 1 -----------------------------------------------------------------------------------------------------
def clocked(F, v, nb, wait=True):
    """The rule of Theorem 4 for a rule F(x, states) -> new state.  Memory: (clock mod 3, present, previous state)."""
    def update(m, x):
        c, now, _ = m[x]
        ahead = {y: (m[y][0] - c) % 3 for y in nb[x]}
        if wait and 2 in ahead.values():
            return m[x]
        view = {y: m[y][2] if d == 1 else m[y][1] for y, d in ahead.items()}
        view[x] = now
        new = F(x, view)
        return m[x] if new == now and 1 not in ahead.values() else ((c + 1) % 3, new, now)
    return update


def two_speeds(F, v, nb, odd=True):
    """The rule of Proposition 1 for a rule F(bit, state, sorted list of the neighbours' (bit, state)).
    Memory: (clock mod 6, (slow, fast), the pair one step earlier).  odd=False drops one condition, as a control."""
    def update(m, x):
        c, a, _ = m[x]
        ahead = [(m[y][0] - c) % 6 for y in nb[x]]
        if 5 in ahead or (1 not in ahead and (c % 2 or not odd) and a[0] == a[1]):
            return m[x]
        pairs = [(v[y], m[y][2] if d == 1 else m[y][1]) for y, d in zip(nb[x], ahead)]
        fast = F(v[x], a[1], sorted((b, p[1]) for b, p in pairs))
        slow = F(v[x], a[0], sorted((b, p[0]) for b, p in pairs)) if c % 2 else a[0]
        return ((c + 1) % 6, (slow, fast), a)
    return update


def expected(F, start, v, nb):
    """The history of every cell according to Proposition 1, and the cycle of F that contains the final pattern."""
    def G(s):
        return [F(v[x], s[x], sorted((v[y], s[y]) for y in nb[x])) for x in range(len(v))]
    slow, fast = [start] * len(v), [start] * len(v)
    pairs = [list(zip(slow, fast))]
    while True:
        fast = G(fast)
        pairs.append(list(zip(slow, fast)))
        if slow == fast:
            break
        slow, fast = G(slow), G(fast)
        pairs.append(list(zip(slow, fast)))
    cycle = [slow]
    while G(cycle[-1]) != slow:
        cycle.append(G(cycle[-1]))
    return [[(t % 6, p[x], pairs[max(t - 1, 0)][x]) for t, p in enumerate(pairs)] for x in range(len(v))], cycle


def spinning(bit, s, N):
    """Six states (seen, k).  seen: a 1 is known.  k counts for ever.  The reading `seen' settles and the memory never stops."""
    return max([s[0], bit] + [m[0] for _, m in N]), (s[1] + 1 + sum(m[0] for _, m in N)) % 3


# ---- Theorem 5 -------------------------------------------------------------------------------------------------------------------------
def block(n, stages, rng):
    """Copies of a run on a small torus inside a block.  Returns whether a cell of too small depth ever differs."""
    nb, v, s, moves = torus(n), [rng.randrange(2) for _ in range(n * n)], [LIVE] * n * n, []
    while len(moves) < stages and any(step(v, s, nb, x) != s[x] for x in range(n * n)):
        x = rng.randrange(n * n)
        if step(v, s, nb, x) != s[x]:
            moves.append(x)
            s[x] = step(v, s, nb, x)
    side = 2 * len(moves) + 2 * n
    big = side + 3
    NB, S, s = torus(big), [LIVE] * big * big, [LIVE] * n * n
    V = [v[i % n * n + j % n] if i < side and j < side else rng.randrange(2) for i in range(big) for j in range(big)]
    cells = [(min(i, j, side - 1 - i, side - 1 - j), i * big + j, i % n * n + j % n) for i in range(side) for j in range(side)]
    differs = False
    for k, x in enumerate(moves, 1):
        s[x] = step(v, s, nb, x)
        chosen = [X for d, X, y in cells if y == x and d >= k]
        rng.shuffle(chosen)
        for X in chosen:
            S[X] = step(V, S, NB, X)
        assert all(S[X] == s[y] for d, X, y in cells if d >= k)
        differs |= any(S[X] != s[y] for d, X, y in cells if d < k)
    return differs


# ---- Corollary 2: the automaton of arXiv:2102.11630 for the exact majority, at most four neighbours per cell ----------------------
# Contributions from -8 to 8 with a mark 0, L, D or R (L, D, R: leader).  Three places are read as the proofs there need them.  A
# leader belongs to the set of states that it sees.  Doubling acts on all contributions from -4 to 4.  Neighbours in phase 1 with the
# root label are counted with their state before the round, like those with another label.  There is one change, see PROOFS.md: in
# phase 2 a cell counts with its new contribution when a broadcast arrives.
ROOT, ERROR, REJECT = 9, "error", "reject"


def after(d):
    return 1 if d == ROOT else (d + 1) % 9


def cancel(q, old):
    if not isinstance(q, tuple):
        return q
    c = [p[0] for p in old if isinstance(p, tuple)]
    x = q[0]
    if x > 4:
        return x - sum(y <= 4 for y in c), q[1]
    if x < -4:
        return x + sum(y >= -4 for y in c), q[1]
    return x + sum(y > 4 for y in c) - sum(y < -4 for y in c), q[1]


def detect(q, seen):
    if REJECT in seen:
        return ERROR
    if ERROR in seen:
        return q[0], "0"
    if all(p[1] in "0L" for p in seen):
        if all(-4 <= p[0] <= 4 for p in seen):
            return q[0], "D"
        if all(p[0] < 0 for p in seen):
            return q[0], "R"
    return q


def level1(s, N):
    """Cancellation with absence detection.  Phases: (0, q), (1, new q, old q, label), (2, q, seen states)."""
    phases = {m[0] for m in N}
    if s[0] == 0:
        labels = {m[3] for m in N if m[0] == 1}
        q = cancel(s[1], [m[2] if m[0] == 1 else m[1] for m in N])
        leader = isinstance(q, tuple) and q[1] == "L"
        if 2 in phases or not (leader or labels):
            return s
        return 1, q, s[1], ROOT if leader else min(after(d) for d in labels if after(after(d)) not in labels)
    if s[0] == 1:
        if 0 in phases or any(m[0] == 1 and m[3] == after(s[3]) for m in N):
            return s
        return 2, s[1], frozenset({s[1]}).union(*[m[2] for m in N if m[0] == 2])
    if 1 in phases:
        return s
    return 0, detect(s[1], s[2]) if isinstance(s[1], tuple) and s[1][1] == "L" else s[1]


def level1_unchanged(s, N):
    """Control: without the change.  In phase 2 a cell also keeps its state before the round, and a broadcast takes it back to it."""
    t = level1(s if s[0] == 1 else s[:3], [m if m[0] == 1 else m[:3] for m in N])
    return (*t, s[2] if s[0] == 1 else s[3]) if t[0] == 2 else t


def last(s):
    return s[2] if s[0] == 1 else s[3] if s[0] == 2 and len(s) == 4 else s[1]


def broadcasts(inner, begin, respond):
    """Three phases that carry a broadcast through the network."""
    def rule(s, N):
        phases = {m[0] for m in N}
        if (s[0] + 2) % 3 in phases:
            return s
        if s[0]:
            return (0, s[1]) if s[0] == 2 else (2, s[1], s[2])
        if 1 in phases:
            f = min(m[2] for m in N if m[0] == 1)
            return 1, respond(f, s[1]), f
        b = begin(s[1])
        return (1, *b) if b else (0, inner(s[1], [m[1] for m in N]))
    return rule


def begin2(s):
    if s[0] == 0 and isinstance(s[1], tuple) and s[1][1] in "DR":
        return ((0, (2 * s[1][0], "L")), "double") if s[1][1] == "D" else ((0, REJECT), "reject")


def respond2(f, s):
    q = last(s)
    if isinstance(q, tuple):
        if q[1] != "0":
            q = ERROR
        elif f == "double" and -4 <= q[0] <= 4:
            q = 2 * q[0], "0"
        elif f == "reject" and q[0] < 0:
            q = REJECT
    return 0, q


def fresh(a, mark):
    return (0, (0, (a, mark))), a


def complete(level1):
    level2 = broadcasts(level1, begin2, respond2)
    return broadcasts(lambda s, N: (level2(s[0], [m[0] for m in N]), s[1]),
                      lambda s: (fresh(s[1], "L"), "reset") if s[0] == (0, (0, ERROR)) else None, lambda f, s: fresh(s[1], "0"))


level3 = complete(level1)


def one_at_a_time(rule, n, v, rng, sweeps):
    """Single updates.  Every cell is updated in every sweep, and broadcasts of leaders run ahead.  Returns the common answer: 0 as
    soon as all cells reject, which never changes again, and 1 if no cell rejects after the last sweep.  Also returns the sums of
    all contributions at the moments at which no cell is in phase 1 or 2."""
    nb, m, sums = torus(n), [(0, fresh(2 * b - 1, "L")) for b in v], set()

    def update(x):
        """Returns whether a phase has changed."""
        old, m[x] = m[x], rule(m[x], [m[y] for y in nb[x]])
        if all(q[0] == q[1][0][0] == q[1][0][1][0] == 0 and isinstance(q[1][0][1][1], tuple) for q in m):
            sums.add(sum(q[1][0][1][1][0] for q in m))
        return (old[0], old[1][0][0]) != (m[x][0], m[x][1][0][0])
    for _ in range(sweeps):
        for x in rng.sample(range(n * n), n * n):
            update(x)
            leaders = [y for y in range(n * n) for q in (last(m[y][1][0][1]),) if q == ERROR or isinstance(q, tuple) and q[1] != "0"]
            todo = [rng.choice(leaders)] if leaders and rng.random() < .5 else []
            while todo:
                y = todo.pop(0)
                if update(y):
                    todo += nb[y]
        rejecting = [last(q[1][0][1]) == REJECT for q in m]
        if all(rejecting):
            return 0, sums
    return None if any(rejecting) else 1, sums


def majority(bit, s, N):
    """The version for simultaneous updates (arXiv:2007.03291, proof of Theorem 11).  The state None is the common start."""
    def first(b):
        a = (0, fresh(1 if b else -1, "L"))
        return a, a, 0
    s, N = s or first(bit), [m or first(b) for b, m in N]
    return (level3(s[0], [m[1] for m in N]), s[1], 1) if s[2] == 0 else (s[0], level3(s[1], [m[0] for m in N]), 0)


def accepts(s):
    return int(all(last(t[1][0][1]) != REJECT for t in s[:2]))


def numbered(F):
    """The same rule with numbers as names of the states, so that they can be sorted, and with a table."""
    names, states, table = {None: 0}, [None], {}

    def rule(bit, s, N):
        key = bit, s, tuple(N)
        if key not in table:
            t = F(bit, states[s], [(b, states[m]) for b, m in N])
            if names.setdefault(t, len(states)) == len(states):
                states.append(t)
            table[key] = names[t]
        return table[key]
    return rule, states


# ---- the payment rule of SPEC.md on a small supplied network ---------------------------------------------------------------------------
def payments(doors, stock, hand, mask, rng):
    """A register with at least two units sends one through its ready door and turns its hand.  Address len(stock) collects.
    Returns the end (holdings, hands, payments per door), the order of the entries in the books and the source masks."""
    stock, hand, mask, sent, book = list(stock), list(hand), list(mask), [[0] * 3 for _ in stock], [[] for _ in stock]
    while True:
        ready = [h for h, k in enumerate(stock) if k > 1]
        if not ready:
            return (stock, hand, sent), book, mask
        h = rng.choice(ready)
        d = hand[h]
        stock[h] -= 1
        sent[h][d] += 1
        hand[h] = (d + 1) % 3
        book[h].append("issue")
        if doors[h][d] < len(stock):
            stock[doors[h][d]] += 1
            book[doors[h][d]].append("receipt")
            mask[doors[h][d]] |= mask[h]


def main():
    rng = random.Random(12)
    # the example of the README: 4 x 4, right bit 1, wrong cells to the north and east of Ada
    nb, ada = torus(4), 5
    v = [1] * 16
    v[nb[ada][0]] = v[nb[ada][1]] = 0
    for order, changes in (([ada] * 3 + [nb[ada][0]] + [ada] * 2, 6), ([nb[ada][0]] * 3 + [nb[ada][1]] * 3, 3)):
        s, count = [LIVE] * 16, 0
        for x in order + list(range(16)) * 12:
            a = step(v, s, nb, x)
            count += x == ada and a != s[x]
            s[x] = a
        assert count == changes and {reading(b, a) for b, a in zip(v, s)} == {1} and s == predicted(v, nb)
        assert s.count(LIVE) == 13 and s.count(COPY1) == 3

    nb = torus(3)
    patterns = sorted({min(tuple(w[(i + a) % 3 * 3 + (j + b) % 3] for i in range(3) for j in range(3)) for a in range(3) for b in range(3))
                       for w in itertools.product((0, 1), repeat=9)})
    sizes = [every_order(w, nb, 1500) for w in patterns]
    runs = 0
    for n in (3, 4, 5, 7):
        nb = torus(n)
        for d in (.3, .5, .5, .7):
            v = [int(rng.random() < d) for _ in range(n * n)]
            for mode in range(3):
                hist = run(lambda m, x: step(v, m, nb, x), [LIVE] * n * n, nb, rng, mode)
                assert [h[-1] for h in hist] == predicted(v, nb) and max(map(len, hist)) - 1 <= 3 * n - 1
                runs += 1
    worst = [many_changes(n) for n in range(3, 9)]
    assert worst == [3 * n - 1 for n in range(3, 9)]
    v = [(i + j) % 3 % 2 for i in range(3) for j in range(3)]
    assert returns(v, torus(3), no_release) and not returns(v, torus(3), step)
    print("Theorem 1: every order of updates for", sum(map(bool, sizes)), "of 64 patterns on 3 x 3,", runs, "random runs;",
          "largest numbers of changes", worst, "| control: without the release condition a run returns")

    tested = 0
    for n in (3, 4, 5):
        nb = torus(n)
        for k in range(1, n):
            for rest in itertools.combinations(range(1, n * n), k - 1):
                for b in (0, 1):
                    v = [b] * n * n
                    for x in (0, *rest):
                        v[x] = 1 - b
                    assert final_readings(v, nb) == {b}
                    tested += 1
        assert final_readings([int(x >= n) for x in range(n * n)], nb) != {1}
    for n in range(4, 41, 4):                   # the two bounds and their sum
        for p in (Fraction(1, 1000), Fraction(1, 100), Fraction(1, 81), Fraction(1, 2)):
            assert n**2 * 2**(n - 1) * p**n + 4 * n**2 * 3**(n - 1) * p**(n // 4) < 2 * n**2 * (81 * p)**(n // 4)
    assert 2 * 100**2 * Fraction(81, 1000)**25 < Fraction(2, 10**23)
    print("Theorem 2: all", tested, "patterns with fewer than n errors, one of them at cell 0, n = 3, 4, 5",
          "| control: a row of n errors stays")

    nb, seen = torus(64), {}
    for d in (.6, .8):
        seen[d] = [final_readings([int(rng.random() < d) for _ in range(4096)], nb) for _ in range(12)]
    assert all(r == {0} for r in seen[.6]) and sum(r == {1} for r in seen[.8]) >= 11
    print("Theorem 3: 64 x 64, density of ones 0.6: all cells read 0 in", sum(r == {0} for r in seen[.6]),
          "of 12 patterns; density 0.8: all read 1 in", sum(r == {1} for r in seen[.8]),
          "of 12 | control: 60 percent ones do not give the reading 1")

    used, broken = set(), False
    for n in (3, 4, 6):
        nb = torus(n)
        for d in (.3, .5, .6):
            v = [int(rng.random() < d) for _ in range(n * n)]
            sync = [[LIVE] * n * n]
            while len(sync) < 2 or sync[-1] != sync[-2]:
                sync.append([step(v, sync[-1], nb, x) for x in range(n * n)])
            sync.pop()
            want = [[(t % 3, p[x], sync[max(t - 1, 0)][x]) for t, p in enumerate(sync)] for x in range(n * n)]
            F = lambda x, s: step(v, s, nb, x)
            for mode in range(3):
                assert run(clocked(F, v, nb), [(0, LIVE, LIVE)] * n * n, nb, rng, mode) == want
            used |= {a for h in want for a in h}
            m = [(0, LIVE, LIVE)] * n * n
            loose, hist = clocked(F, v, nb, wait=False), [[a] for a in m]
            for _ in range(40 * n * n):
                x = rng.randrange(n * n)
                if loose(m, x) != m[x]:
                    m[x] = loose(m, x)
                    hist[x].append(m[x])
            broken |= any(h[:len(w)] != w[:len(h)] for h, w in zip(hist, want))
    assert len(used) <= 39 and broken
    print("Theorem 4: one history for all orders,", len(used), "memories used (bound 39) | control: without waiting the histories differ")

    assert any([block(3, 8, rng) for _ in range(4)])
    print("Theorem 5: copies of a run inside a block agree from depth i on | control: closer to the border they can differ")

    cases = 0
    for n in (3, 4, 5):
        nb = torus(n)
        for ones in (0, 1, 3):
            v = rng.sample([1] * ones + [0] * (n * n - ones), n * n)
            want, cycle = expected(spinning, (0, 0), v, nb)
            assert len(cycle) > 1 and {a[0] for p in cycle for a in p} == {min(ones, 1)}
            for mode in range(3):
                assert run(two_speeds(spinning, v, nb), [(0, ((0, 0),) * 2, ((0, 0),) * 2)] * n * n, nb, rng, mode) == want
            hist = run(two_speeds(spinning, v, nb, odd=False), [(0, ((0, 0),) * 2, ((0, 0),) * 2)] * n * n, nb, rng, 2)
            assert max(map(len, hist)) == 1                 # the control stops at once, also if a 1 is present
            cases += 1
    nb = torus(3)
    for _ in range(40):
        table, q = {}, rng.choice((2, 3))

        def F(bit, s, N):
            return table.setdefault((bit, s, tuple(N)), s if rng.random() < .5 else rng.randrange(q))
        v = [rng.randrange(2) for _ in range(9)]
        want, _ = expected(F, 0, v, nb)
        if len(want[0]) < 400:
            assert run(two_speeds(F, v, nb), [(0, (0, 0), (0, 0))] * 9, nb, rng, rng.randrange(3)) == want
            cases += 1
    print("Proposition 1:", cases, "rules and patterns, one history for all orders | control: without the odd clock nothing starts")

    F, states = numbered(majority)
    answers = []
    for n, ones in ((3, 2), (3, 4), (3, 5), (3, 8), (4, 7), (4, 8), (4, 8)):
        nb, v = torus(n), rng.sample([1] * ones + [0] * (n * n - ones), n * n)
        want, cycle = expected(F, 0, v, nb)
        assert {accepts(states[a]) for p in cycle for a in p} == {int(2 * ones >= n * n)}
        if n == 3:
            assert run(two_speeds(F, v, nb), [(0, (0, 0), (0, 0))] * n * n, nb, rng, rng.randrange(2)) == want
        answers.append((n * n, ones, int(2 * ones >= n * n)))
    doubled = [2**k for k in range(400)]
    for ones in (2, 4, 5, 5, 8):                # the automaton itself, one cell at a time.  The sum is only doubled.
        answer, sums = one_at_a_time(level3, 3, rng.sample([1] * ones + [0] * (9 - ones), 9), rng, 300)
        assert answer == int(2 * ones >= 9) and sums <= {(2 * ones - 9) * k for k in doubled}
    both = []
    for rule in (level3, complete(level1_unchanged)):
        r = random.Random(83)
        both.append(one_at_a_time(rule, 3, r.sample([1] * 5 + [0] * 4, 9), r, 150))
    assert both[0][0] == 1 and both[0][1] <= set(doubled) and not both[1][1] <= set(doubled)
    print("Corollary 2: (cells, ones, final reading)", answers,
          "| control: without the change the sum of the numbers is not preserved")

    runs = [payments([(1, 2, 6), (0, 3, 4), (0, 5, 3), (2, 1, 5), (1, 5, 6), (3, 4, 2)], [9, 0, 4, 1, 7, 2], [0, 1, 2, 0, 1, 1],
                     [1, 2, 4, 8, 16, 0], rng) for _ in range(20)]
    assert all(end == runs[0][0] for end, _, _ in runs)
    assert any(book != runs[0][1] for _, book, _ in runs)
    print("Payments on six registers and one collector: holdings, hands and payments per door agree for 20 orders, the books do not")
    # the example of the README: X and Y hold two units, X pays Y, and the next doors of Y lead to Z and W
    masks = {tuple(payments([(1, 4, 4), (2, 3, 4), (4, 4, 4), (4, 4, 4)], [2, 2, 0, 0], [0] * 4, [1, 2, 0, 0], rng)[2]) for _ in range(30)}
    assert masks == {(1, 3, 2, 3), (1, 3, 3, 3)}


if __name__ == "__main__":
    main()
