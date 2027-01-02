"""Match U's purchase cuts with P's echo and check two competing calendars."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[2]
LAB = HERE / "experiments/collective_current/phase_transport/half_rate/independent_time"
B = run_path(str(LAB / "between_jobs.py"))
E = B["E"]


def compare(q, chart, u, p, cuts, sends, echoes):
    """Extend both calendars through every recorded site. Indices start at zero."""
    from collections import defaultdict

    nodes = {(a, i) for a, book in q.items() for i in range(len(book))}
    predecessors = {v: [] for v in nodes}
    children = defaultdict(list)
    sent, received = {}, {}
    for a, book in q.items():
        count = Counter()
        for i, w in enumerate(book):
            if i:
                predecessors[a, i].append((a, i-1))
            if w < 3:
                pair, table = (a, chart[a][0][w]), sent
            else:
                pair, table = (chart[a][1][w-3], a), received
            count[pair] += 1
            table[(*pair, count[pair])] = a, i
    for t in sent.keys() & received.keys():
        predecessors[received[t]].append(sent[t])
    indegree = {v: len(edges) for v, edges in predecessors.items()}
    for v, edges in predecessors.items():
        for y in edges:
            children[y].append(v)
    order = [v for v in nodes if not indegree[v]]
    for v in order:
        for y in children[v]:
            indegree[y] -= 1
            if not indegree[y]:
                order.append(y)
    assert len(order) == len(nodes)

    paths = E["paths"](202, 0, q)
    offset = chart[u][1].index(p) - chart[u][1].index(E["S"])
    ref = E["dates"](202, 0, paths, 8, offset)
    fixed = {received[t]: when + 3 * (t[1] != u) for t, when in ref.items()}
    for delay in (6, 12):
        pins = fixed.copy()

        def pin(v, t):
            assert pins.setdefault(v, t) == t

        for i in range(8):
            t = 242 + 24*i
            assert fixed[u, cuts[2*i]] == t
            pin((u, cuts[2*i+1]), t+delay)
        for i in range(4):
            t = 242 + 48*i
            pin((p, sends[i]), t-1)
            if i < 3:
                pin((p, echoes[5+i]), t+24+delay+2)
        latest = {}
        for v in order:
            lower = max((latest[z] for z in predecessors[v]), default=float("-inf"))
            if v in pins:
                assert pins[v] > lower, (v, pins[v], lower, delay)
                latest[v] = pins[v]
            else:
                latest[v] = lower
    return len(nodes)


def panel():
    _, _, matched = B["check"]()
    supplied = E["load"]()
    held = E["load"](True)
    rows = Counter()
    patches = Counter()
    total = 0
    for k, word in matched.items():
        level, reverse, priority, case, edit, occupied = k
        if occupied:
            continue
        q = (supplied if edit == "base" else held)[k]
        assert level == 202 and priority == 0 and word == "2010" * 4
        chart, names, _ = E["panel"](level, priority)
        u, p = names[65180], names[65157]
        pulses = [i for i, v in enumerate(q[p]) if v < 3 and chart[p][0][v] == u]
        receipts = [i for i, v in enumerate(q[u]) if v >= 3 and chart[u][1][v-3] == p]
        cuts = [g[-1] for g in B["groups"](q[u])[17:33]]
        sends = tuple(pulses[4:8])
        dates = tuple(receipts[4:8])
        blocks = tuple(tuple(q[p][x+1:y+1]) for x, y in zip(sends, sends[1:]))
        assert sends == (27, 33, 39, 45)
        assert blocks == ((4, 0, 3, 5, 1, 2),) * 3
        assert dates == tuple(cuts[::4])
        assert tuple(v-cuts[0] for v in cuts) == (
            0, 2, 3, 4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 22
        )
        replies = [i for i, v in enumerate(q[u]) if v < 3 and chart[u][0][v] == p]
        echoes = [i for i, v in enumerate(q[p]) if v >= 3 and chart[p][1][v-3] == u]
        # Match the directed payment and the first issue after a given intake.
        groups = B["groups"](q[p])
        for j in range(3):
            i = 5+j
            assert dates[j] < replies[i] == cuts[4*j+3] < dates[j+1]
            assert replies[i-1] < dates[j]
            assert sends[j] < echoes[i] == sends[j]+3 < sends[j+1]
            k = next(m for m, block in enumerate(groups) if sends[j] in block)
            assert groups[k][-1] == sends[j]
            assert groups[k+3] == [echoes[i], echoes[i]+1]
            assert groups[k+4][-1] == sends[j+1]
        total += compare(q, chart, u, p, cuts, sends, echoes)
        patches[reverse] += 1
        rows[edit == "base", 1+dates[0]] += 1
    assert patches == {False: 23, True: 3}
    assert rows == {(True, 27): 6, (False, 27): 16, (False, 26): 4}
    print("Verified entries", total)
    print("Blank panels by original setting and P5 at U", dict(rows))


def margins():
    # Wrong-answer probability 10^-8. Absolute overlap error ≤ 2*10^-4.
    eta, pi = Q(1, 5000), Q(22, 7)
    slack = Q(1, 50)
    triple = Q(21, 10) / Q(92, 100) + Q(76, 100)
    assert 2 * triple < Q(61, 10)
    assert Q(8, 3) * 2 < Q(61, 10)
    assert Q(11, 4)**2 + Q(3, 2)**2 < Q(16, 5)**2
    assert 1 + (pi/2)**2 < 4
    # Subtract the paired upper bound, taking the adverse endpoint of pi.
    assert Q(1, 25) - Q(21, 1000) == Q(19, 1000)
    assert 6 - Q(8, 3) - Q(16, 5) > Q(19, 1000)
    assert Q(16, 3) + Q(38, 1000) - 5*pi/3 - slack - eta * (Q(61, 10) + 2*(Q(16, 5)+240)) > 0
    assert (Q(12, 7)-Q(5, 3))*3 - slack - eta*(Q(61, 10) + Q(48, 7)) > 0
    rho = Q(1, 300)
    spread = (1 + rho) / (1 - rho)
    lower = 3 / (3 + spread)
    assert lower == Q(897, 1198)
    assert lower / (1-lower) / 2 == Q(897, 602)
    assert Q(897, 602) > Q(149, 100)
    assert Q(2, 3) < Q(33, 48) < lower < Q(3, 4) < Q(39, 48)
    for delay in (6, 12):
        cycle = 48 // delay
        events = [24*j + i*delay for j in range(8) for i in range(2)]
        word = "2010"*4
        labels = {}
        for t, answer in zip(events, word, strict=True):
            assert labels.setdefault((t // delay) % cycle, answer) == answer
        assert sum(2*j for j in range(cycle)) == cycle*(cycle-1)


def check():
    margins()
    panel()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
