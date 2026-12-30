"""Weigh one circuit and distinguish periodic responses using only the outside books."""
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import groupby, product


def crossings(chart, circuit, books, length):
    """Deduce forced contacts, allowing unreported idle visits at every reader."""
    inside = set(circuit)
    assert inside.isdisjoint(books) and books.keys() <= chart.keys()
    rim = {v for u in inside for v in chart[u][0]} - inside
    assert len(inside) == len(rim) == 7 and rim <= books.keys()
    arcs, incidences, boundary = [], {}, []
    order = set()
    for u, word in books.items():
        seen = Counter()
        out, priority = chart[u]
        previous = None
        intake = None
        for j, (incoming, group) in enumerate(groupby(word, key=lambda a: a % 8 >= 3)):
            # Every further block is later than j. Keep extra witnesses for upper bounds.
            if j >= length+8:
                break
            block = (u, j)
            order.add(block)
            ops = list(group)
            slots = [q % 8 - 3*incoming for q in ops]
            assert 0 < len(slots) <= 3 and set(slots) <= {0, 1, 2}
            if incoming:
                intake = len(ops)
                assert slots == sorted(set(slots))
                if j:
                    arcs.append((previous, block, 1))
            else:
                assert all(a == (slots[0]+i) % 3 for i, a in enumerate(slots))
                if j:
                    assert len(ops) == intake
                    arcs.extend(((previous, block, 1), (block, previous, -1)))
                else:
                    # An issue before any intake is an opening dispatch.
                    assert u % 2 == 0
                    arcs.append((block, None, 0))
            for q, slot in zip(ops, slots, strict=True):
                v = (priority if incoming else out)[slot]
                edge = (v, u) if incoming else (u, v)
                seen[edge] += 1
                if v in inside:
                    boundary.append((block, edge))
                else:
                    ticket = (*edge, seen[edge])
                    if ticket in incidences:
                        other, mask = incidences[ticket]
                        assert mask == q//8 and other[0] == v
                        arcs.extend(((other, block, 0), (block, other, 0)))
                    else:
                        incidences[ticket] = block, q//8
            previous = block
    # Each arc (u,v,k) means index[v] >= index[u] + k. Reverse all
    # arcs on negated indices for upper bounds. None denotes release.
    low = {b: b[1] for b in order}
    low[None] = 0

    def close(bounds, constraints):
        adj = defaultdict(list)
        for u, v, k in constraints:
            adj[u].append((v, k))
        queue = deque(bounds)
        while queue:
            u = queue.popleft()
            for v, k in adj[u]:
                if bounds[u]+k > bounds.get(v, -10**9):
                    bounds[v] = bounds[u]+k
                    assert bounds[v] <= len(order) and bounds[None] == 0
                    queue.append(v)

    close(low, arcs)
    upper = {None: 0}
    close(upper, ((v, u, k) for u, v, k in arcs))
    for b in order:
        assert low[b] <= -upper.get(b, -10**9)
    rows = [set() for _ in range(length)]
    for b, edge in boundary:
        j = low[b]
        if j < length:
            assert upper.get(b) == -j, (b, j, upper.get(b))
            assert edge not in rows[j]
            rows[j].add(edge)
    return rows


def canonical(chart, circuit, rows):
    """Rotate each door list to start at a chosen interior neighbour."""
    units = tuple(dict.fromkeys(circuit))
    assert tuple(u % 2 for u in units) == (0, 1, 0, 1, 0, 1, 0)
    names = {u: i for i, u in enumerate(units)}
    ports = []
    for u in units:
        out = chart[u][0]
        anchor = min(v for v in range(7) if units[v] in out)
        k = out.index(units[anchor])
        for v in out[k:]+out[:k]:
            names.setdefault(v, len(names))
        ports.append(tuple(names[v] for v in out[k:]+out[:k]))
    assert len(names) == 14

    def encode(row):
        arrivals = Counter(v for u, v in row if v in units)
        return tuple(arrivals[u] for u in units), frozenset(names[v] for u, v in row if u in units)

    return tuple(ports), tuple(map(encode, rows))


def step(ports, state, arrivals):
    balances, doors = state
    after = list(arrivals)
    next_doors = list(doors)
    outside = set()
    for i, n in enumerate(balances):
        for _ in range(n):
            target = ports[i][next_doors[i]]
            next_doors[i] = (next_doors[i]+1) % 3
            if target < 7:
                after[target] += 1
            else:
                outside.add(target)
    return (tuple(after), tuple(next_doors)), outside


def candidates(ports, first):
    # A missing opening issue leaves all three doors possible. Filter only
    # by the exterior targets of the opening dispatch at each even station.
    choices = []
    for i, row in enumerate(ports):
        seen = first.intersection(row)
        choices.append([(n, d) for n in range(1 if i % 2 else 4) for d in range(3)
                        if {v for v in (row+row)[d:d+n] if v >= 7} == seen])
    for pairs in product(*choices):
        yield tuple(zip(*pairs))


@cache
def infer(ports, stream):
    """Count every possible start and retain distinct endings."""
    live = Counter()
    for state in candidates(ports, stream[0][1]):
        live[state, sum(state[0])] += 1
    counts = []
    for incoming, expected in stream:
        following = Counter()
        for (state, opening), multiplicity in live.items():
            end, out = step(ports, state, incoming)
            if out == expected:
                following[end, opening] += multiplicity
        live = following
        totals = Counter()
        for (_, opening), n in live.items():
            totals[opening] += n
        assert totals
        counts.append(dict(totals))
    return counts, {state for state, _ in live}


def response(ports, state, stream, k, route):
    # State starts just before dispatch 4k. In the first shot A pays the
    # exterior reader as its extra job. In the second shot a relay intervenes.
    t = 4*k
    if route:
        for j in (t, t+1):
            state = step(ports, state, stream[j][0])[0]
        t += 2
    amounts, hands = state
    counts = list(amounts)
    counts[6 if route else 0] += 1
    # A fourth job would wait for a later visit, past this readout.
    counts = tuple(min(3, q) for q in counts)
    shadow, out = step(ports, (counts, hands), stream[t][0])
    if route:
        _, out = step(ports, shadow, stream[t+1][0])
    return int((12 if route else 7) in out)


def spectrum(ports, stream):
    """Continue each distinct ten-comparison ending on the repeating input."""
    assert ports == ((1, 7, 8), (0, 2, 6), (1, 9, 3), (2, 10, 4),
                     (3, 11, 5), (4, 12, 6), (1, 5, 13))
    assert len(stream) == 10 and stream[4:] == stream[:-4]
    _, live = infer(ports, stream)
    assert len(live) == 42
    drive = stream[:4]*5
    classes = defaultdict(set)
    for state in live:
        visits = {10: state}
        for t in range(10, 20):
            arrivals, expected = drive[t]
            visits[t+1], out = step(ports, visits[t], arrivals)
            assert out == expected
        assert visits[12] == visits[20]
        reply = tuple(response(ports, visits[k*4], drive, k, r)
                      for r in (0, 1) for k in (3, 4))
        assert (reply[0] == reply[1]) == (visits[12] == visits[16])
        assert all(visits[12] != visits[j] for j in (13, 14))
        classes[reply].add(visits[20])
    assert {bits: len(v) for bits, v in classes.items()} == {
        (0, 0, 0, 0): 10, (0, 0, 1, 1): 4, (1, 1, 0, 0): 14, (1, 1, 1, 1): 12,
        (0, 1, 1, 0): 1, (1, 0, 0, 1): 1}
    return classes
