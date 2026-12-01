"""The service of a gateway: the law between two observers on their whole contents.

One cell is one observer. On a cell with one unit of the registered load at every port, the content of an
observer is a filling of the five least-cost levels of the framed loads: up to three loads of port load +2 and up
to two of port load −3. A gateway is the seam between a port of one cell and a port of another.

One service of a gateway, at the gateway's own event number:

1. Write. For each framed species whose two counts differ by two or more, one load leaves the fuller observer
   for the other, carried through the chart of the gateway.
2. Reading. Both observers read at which ports their framed loads are found. A load continues in the state of
   the least-cost level that belongs to that port.
3. One fair bit of the gateway and its event number: the two observers exchange their whole contents, each port
   carried by the chart.

The shared record of a service is the two signed contrasts and the bit. Each observer also holds its own ports.
Repair is complete when no write can act again, which is when the counts of each species differ by at most one
over the whole carrier.

Order of service. Every gateway has a colour, and the three gateways of an observer have three different
colours. An observer serves its gateways in the order of their colours, and a gateway acts when it is next for
both of its observers. Every draw belongs to a gateway and its event number, so no record depends on a schedule.

Charts. An observer is charted from one of its gateway ports: that port goes to label 0 and its other two
gateway ports to the least position. The chart of a gateway is the map from the chart of one end to the chart of
the other. It uses the incidence of the cell and the three gateway ports of each end.

The class register. The class of a content is 3 × (loads of port load −3) − 2 × (loads of port load +2) modulo 6.
The class that one service carries from the first end of a gateway to the second is a function of its shared
record, and the register of a gateway is the sum of these classes over its services. The class of an observer's
content is then its class at the start plus the signed sum of the registers of its three gateways.

The service is declared. Through the one seam of a gateway the exchange of whole contents is a word of twelve
visits, which is not compiled here.
"""
from __future__ import annotations

from collections import Counter, deque
from functools import lru_cache
from itertools import combinations

import numpy as np

from model.executable_model import CELL_SEAMS, federation, rotations

from . import law, turns

PORTS = law.PORTS
LEVELS = (0, 1, 2)
SEEDS = (11, 12, 13)
SUBSETS = {n: list(combinations(range(PORTS), n)) for n in range(4)}
LIMIT = {law.A.name: 3, law.B.name: 2}


def r6(x):
    return round(float(x), 6) + 0.0


@lru_cache(maxsize=None)
def group():
    """The sixty rotations as port maps, with their products (first index after second) and inverses."""
    maps = [tuple(int(p) for p in g) for g in rotations()]
    index = {g: i for i, g in enumerate(maps)}
    product = np.array([[index[tuple(maps[i][p] for p in maps[j])] for j in range(len(maps))] for i in range(len(maps))])
    inverse = np.array([index[tuple(int(x) for x in np.argsort(maps[i]))] for i in range(len(maps))])
    return maps, product, inverse, index[tuple(range(PORTS))]


def pointed(mouths, port):
    """The rotation that takes ``port`` to label 0 and the gateway ports of the cell to the least position."""
    maps, _, _, _ = group()
    best = {}
    for i, g in enumerate(maps):
        if g[port] == 0:
            best.setdefault(tuple(sorted(g[m] for m in mouths)), []).append(i)
    least = best[min(best)]
    if len(least) != 1:
        raise ArithmeticError('the gateway ports do not fix the chart of the cell')
    return least[0]


class Sphere:
    """A spherical federation as observers and gateways."""

    def __init__(self, level):
        car = federation(level)
        self.level, self.cells = level, car.n // PORTS
        ends = sorted((min(int(a), int(b)), max(int(a), int(b))) for a, b in car.external)
        self.gu = np.array([a // PORTS for a, _ in ends])
        self.gv = np.array([b // PORTS for _, b in ends])
        self.pu = np.array([a % PORTS for a, _ in ends])
        self.pv = np.array([b % PORTS for _, b in ends])
        self.gates = len(ends)
        mouths = [[] for _ in range(self.cells)]
        self.at = [[] for _ in range(self.cells)]
        for g in range(self.gates):
            mouths[self.gu[g]].append(int(self.pu[g]))
            mouths[self.gv[g]].append(int(self.pv[g]))
            self.at[self.gu[g]].append(g)
            self.at[self.gv[g]].append(g)
        if {len(m) for m in mouths} != {3}:
            raise ArithmeticError('an observer does not have three gateways')
        self.mouths = mouths
        _, product, inverse, self.identity = group()
        self.chart = np.array([product[inverse[pointed(mouths[v], pv)], pointed(mouths[u], pu)]
                               for u, v, pu, pv in zip(self.gu, self.gv, self.pu, self.pv)])      # from u to v
        self.colour = self._colour()
        self.colours = int(self.colour.max()) + 1
        self.by_colour = [np.flatnonzero(self.colour == k) for k in range(self.colours)]

    def _colour(self):
        colour = np.full(self.gates, -1)
        used = [0] * self.cells
        for g in range(self.gates):
            mask = used[self.gu[g]] | used[self.gv[g]]
            k = 0
            while mask >> k & 1:
                k += 1
            colour[g] = k
            used[self.gu[g]] |= 1 << k
            used[self.gv[g]] |= 1 << k
        return colour

    def rotations_of_closed_paths(self):
        """The rotations that closed paths of gateway crossings from observer 0 realize."""
        maps, product, inverse, identity = group()
        frame = {0: identity}
        todo = deque([0])
        steps = {}
        for g in range(self.gates):
            steps[int(self.gu[g]), int(self.gv[g])] = int(self.chart[g])
            steps[int(self.gv[g]), int(self.gu[g])] = int(inverse[self.chart[g]])
        while todo:
            u = todo.popleft()
            for g in self.at[u]:
                v = int(self.gv[g]) if int(self.gu[g]) == u else int(self.gu[g])
                if v not in frame:
                    frame[v] = int(product[steps[u, v], frame[u]])
                    todo.append(v)
        loops = {int(product[inverse[frame[v]], product[c, frame[u]]]) for (u, v), c in steps.items()} - {identity}
        found, stack = {identity}, [identity]
        while stack:
            x = stack.pop()
            for g in loops:
                y = int(product[g, x])
                if y not in found:
                    found.add(y)
                    stack.append(y)
        carried = all(maps[c][pu] == pv for c, pu, pv in zip(self.chart, self.pu, self.pv))
        return len(found), carried


def order_of(rotation):
    """The order of a rotation of the cell, from the cycles of its port map."""
    maps, _, _, _ = group()
    order, seen = 1, set()
    for p in range(PORTS):
        length, q = 0, p
        while q not in seen:
            seen.add(q)
            q, length = maps[rotation][q], length + 1
        if length:
            order = order * length // np.gcd(order, length)
    return int(order)


def observer_loop_charts(sphere):
    """Successive gateway charts on each five- or six-observer loop around a corner."""
    _, _, inverse, _ = group()
    step, across = {}, [[] for _ in range(sphere.cells)]
    for g in range(sphere.gates):
        u, v = int(sphere.gu[g]), int(sphere.gv[g])
        step[u, v], step[v, u] = int(sphere.chart[g]), int(inverse[sphere.chart[g]])
        across[u].append(v)
        across[v].append(u)
    found = {}
    for c in range(sphere.cells):
        for a, b in combinations(across[c], 2):
            back = {a: None}
            todo = deque([a])
            while b not in back:
                x = todo.popleft()
                for y in across[x]:
                    if y != c and y not in back:
                        back[y] = x
                        todo.append(y)
            path = [b]
            while back[path[-1]] is not None:
                path.append(back[path[-1]])
            found.setdefault(frozenset([c, *path]), [c, *reversed(path)])
    if len(found) != sphere.gates - sphere.cells + 2:
        raise ArithmeticError('the loops of observers are not the faces of a sphere')
    return [tuple(step[x, y] for x, y in zip(loop, loop[1:] + loop[:1])) for loop in found.values()]


def loops_of_observers(sphere):
    """Lengths and orders of the chart rotations. Each gateway also samples a fresh port."""
    _, product, _, identity = group()
    out = []
    for charts in observer_loop_charts(sphere):
        around = identity
        for chart in charts:
            around = int(product[chart, around])
        out.append((len(charts), order_of(around)))
    return out


def coin(seed, gate, event):
    """The fair bit of a gateway at its own event number."""
    x = (seed * 0x9E3779B97F4A7C15 + gate * 0xBF58476D1CE4E5B9 + event * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    x ^= x >> 31
    x = (x * 0xD6E8FEB86659FD93) & 0xFFFFFFFFFFFFFFFF
    x ^= x >> 29
    return (x >> 17) & 1


def start(sphere, seed, fill=0.5):
    """Counts of the two framed species at the start: every level filled with the given probability."""
    rng = np.random.default_rng([seed, sphere.level, 1])
    return [int(x) for x in rng.binomial(3, fill, sphere.cells)], [int(x) for x in rng.binomial(2, fill, sphere.cells)]


def complete(na, nb):
    return max(na) - min(na) <= 1 and max(nb) - min(nb) <= 1


def serve_counts(sphere, na, nb, gate, event, seed):
    """One service on the counts. Returns the shared record."""
    u, v = int(sphere.gu[gate]), int(sphere.gv[gate])
    record = (na[u] - na[v], nb[u] - nb[v], coin(seed, gate, event))
    for counts, d in ((na, record[0]), (nb, record[1])):
        if abs(d) >= 2:
            counts[u] -= 1 if d > 0 else -1
            counts[v] += 1 if d > 0 else -1
    if record[2]:
        na[u], na[v] = na[v], na[u]
        nb[u], nb[v] = nb[v], nb[u]
    return record


def run_counts(sphere, seed, fill=0.5):
    """The count law in rounds until repair is complete. Returns counts at the start and end and all shared records."""
    na, nb = start(sphere, seed, fill)
    first = (list(na), list(nb))
    records = []
    while not complete(na, nb):
        row = [None] * sphere.gates
        for gates in sphere.by_colour:
            for g in gates:
                row[g] = serve_counts(sphere, na, nb, int(g), len(records), seed)
        records.append(row)
    return first, (na, nb), records


def run_in_random_order(sphere, seed, rounds, rng, fill=0.5):
    """The count law served in a random order that keeps every observer's own order of its gateways."""
    na, nb = start(sphere, seed, fill)
    order = [sorted(gates, key=lambda g: sphere.colour[g]) for gates in sphere.at]
    position = [0] * sphere.cells
    events = [0] * sphere.gates
    records = [[None] * sphere.gates for _ in range(rounds)]

    def is_ready(g):
        return events[g] < rounds and all(position[c] // 3 == events[g] and order[c][position[c] % 3] == g
                                          for c in (int(sphere.gu[g]), int(sphere.gv[g])))

    ready = [g for g in range(sphere.gates) if is_ready(g)]
    while ready:
        g = ready.pop(int(rng.integers(len(ready))))
        records[events[g]][g] = serve_counts(sphere, na, nb, g, events[g], seed)
        events[g] += 1
        for c in (int(sphere.gu[g]), int(sphere.gv[g])):
            position[c] += 1
        for c in (int(sphere.gu[g]), int(sphere.gv[g])):
            h = order[c][position[c] % 3]
            if h not in ready and is_ready(h):
                ready.append(h)
    if any(e != rounds for e in events):
        raise ArithmeticError('the order of service came to a halt')
    return (na, nb), records


# ------------------------------------------------------------------------------------- contents with port readings
def own(species, port):
    """The state of the least-cost level that belongs to one port, in the coordinates of the level."""
    basis = turns.code(species)
    return np.sqrt(PORTS / basis.shape[1]) * basis[port].conj()


def amplitudes(species, vectors, count):
    """Amplitude of finding loads with the given level states at every set of ``count`` ports."""
    if count == 0:
        return np.ones(1, complex)
    table = turns.code(species) @ np.asarray(vectors).T
    return np.linalg.det(np.array([table[list(s)] for s in SUBSETS[count]]))


def read(species, ports, rng):
    """The observer reads its loads again. Returns the new ports and the sum of the reading probabilities."""
    count = len(ports)
    if count == 0:
        return (), 1.0
    p = np.abs(amplitudes(species, [own(species, q) for q in ports], count)) ** 2
    gram = np.array([[np.vdot(own(species, a), own(species, b)) for b in ports] for a in ports])
    return SUBSETS[count][rng.choice(len(p), p=p / p.sum())], float(p.sum() / abs(np.linalg.det(gram)))


def write_and_read(species, giver, taker, chart, rng):
    """One load moves from the giver to the taker through the chart; both then read."""
    n, m = len(giver), len(taker)
    gv = [own(species, q) for q in giver]
    tv = [own(species, q) for q in taker]
    amp = np.zeros((len(SUBSETS[n - 1]), len(SUBSETS[m + 1])), complex)
    for j in range(n):
        amp += (-1) ** (n - 1 - j) * np.outer(amplitudes(species, gv[:j] + gv[j + 1:], n - 1),
                                              amplitudes(species, [chart @ gv[j]] + tv, m + 1))
    p = (np.abs(amp) ** 2).ravel()
    i = rng.choice(len(p), p=p / p.sum())
    return SUBSETS[n - 1][i // amp.shape[1]], SUBSETS[m + 1][i % amp.shape[1]]


def run_contents(sphere, seed, fill=0.5):
    """The law with port readings until repair is complete: shared records, every observer's ports, norms."""
    maps, _, inverse, _ = group()
    na, nb = start(sphere, seed, fill)
    rng0 = np.random.default_rng([seed, sphere.level, 3])
    state = [[SUBSETS[n][rng0.integers(len(SUBSETS[n]))] for n in (na[c], nb[c])] for c in range(sphere.cells)]
    on_code = {(i, s.name): turns.rotation_on_code(maps[i], (s,)) for i in range(len(maps)) for s in law.FRAMED}
    records, history, norms = [], [[] for _ in range(sphere.cells)], []
    while not all(max(len(s[k]) for s in state) - min(len(s[k]) for s in state) <= 1 for k in (0, 1)):
        row = [None] * sphere.gates
        for gates in sphere.by_colour:
            for g in gates:
                g = int(g)
                u, v = int(sphere.gu[g]), int(sphere.gv[g])
                rng = np.random.default_rng([seed, g, len(records)])
                bit = coin(seed, g, len(records))
                c = int(sphere.chart[g])
                there, back = maps[c], maps[int(inverse[c])]
                contrast = []
                for k, species in enumerate(law.FRAMED):
                    d = len(state[u][k]) - len(state[v][k])
                    contrast.append(d)
                    if d >= 2:
                        state[u][k], state[v][k] = write_and_read(species, list(state[u][k]), list(state[v][k]),
                                                                  on_code[c, species.name], rng)
                    elif d <= -2:
                        state[v][k], state[u][k] = write_and_read(species, list(state[v][k]), list(state[u][k]),
                                                                  on_code[int(inverse[c]), species.name], rng)
                    else:
                        for x in (u, v):
                            state[x][k], norm = read(species, state[x][k], rng)
                            norms.append(norm)
                    if bit:
                        state[u][k], state[v][k] = (tuple(sorted(back[q] for q in state[v][k])),
                                                    tuple(sorted(there[q] for q in state[u][k])))
                row[g] = (contrast[0], contrast[1], bit)
                for x in (u, v):
                    history[x].append((g, len(records), state[x][0], state[x][1]))
        records.append(row)
    return records, history, norms


def band_weights(history, lag=1):
    """Covariance of an observer's port records ``lag`` events apart, per direction of each band of port deviations."""
    adjacency = np.zeros((PORTS, PORTS))
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    values, vectors = np.linalg.eigh(adjacency)
    bands = {name: vectors[:, np.abs(values - value) < 1e-9] for name, value in (("3", 5 ** 0.5), ("5", -1.0), ("3'", -(5 ** 0.5)))}
    out = {}
    for k, species in enumerate(law.FRAMED):
        first, second = [], []
        for events in history:
            marks = np.zeros((len(events), PORTS))
            for i, event in enumerate(events):
                marks[i, list(event[2 + k])] = 1
            keep = (marks[:-lag].sum(axis=1) > 0) & (marks[lag:].sum(axis=1) > 0)
            first.append(marks[:-lag][keep])
            second.append(marks[lag:][keep])
        first, second = np.vstack(first), np.vstack(second)
        first = first - first.mean(axis=1, keepdims=True)
        second = second - second.mean(axis=1, keepdims=True)
        covariance = first.T @ second / len(first)
        out[species.name] = {'pairs_of_records': int(len(first)),
                             **{name: r6(np.trace(v.T @ covariance @ v) / v.shape[1]) for name, v in bands.items()}}
    return out


def distances_from(sphere, start):
    """Number of gateways between an observer and every other observer."""
    far = {start: 0}
    todo = deque([start])
    while todo:
        u = todo.popleft()
        for g in sphere.at[u]:
            v = int(sphere.gv[g]) if int(sphere.gu[g]) == u else int(sphere.gu[g])
            if v not in far:
                far[v] = far[u] + 1
                todo.append(v)
    return far


def one_content(sphere, seed, content, rounds):
    """One content prepared at observer 0 of an empty federation: where observers find a load, round by round.

    Returns for every round the observers that hold a load and their blocks, and the first round in which each
    observer holds the whole prepared block.
    """
    na, nb = [0] * sphere.cells, [0] * sphere.cells
    na[0], nb[0] = content
    found, first = [], {0: 0}
    for event in range(rounds):
        for gates in sphere.by_colour:
            for g in gates:
                serve_counts(sphere, na, nb, int(g), event, seed)
        holders = {c: (na[c], nb[c]) for c in range(sphere.cells) if na[c] or nb[c]}
        found.append(holders)
        for c, block in holders.items():
            if block == tuple(content):
                first.setdefault(c, event + 1)
    return found, first


def contents_in_an_empty_federation(rounds=60):
    """A prepared content persists and is found by other observers; a control content is taken apart by the write."""
    out = {'preparation': 'one content at observer 0, every other observer empty', 'rounds': rounds,
           'transport': 'serviced: the declared service of the gateways'}
    for level in LEVELS:
        sphere = Sphere(level)
        far = distances_from(sphere, 0)
        entry = {}
        for name, content in (('one load of each species', (1, 1)), ('control: two +2 loads', (2, 0))):
            intact, reached, arrival, quiet, gone = [], [], {}, [], []
            for seed in SEEDS:
                found, first = one_content(sphere, seed, content, rounds)
                whole = [sum(block == tuple(content) for block in holders.values()) == 1 and len(holders) == 1
                         for holders in found]
                intact.append(sum(whole))
                gone.append(next((i + 1 for i, ok in enumerate(whole) if not ok), None))
                reached.append(len(first))
                quiet.append(sphere.cells - len(first))
                for c, event in first.items():
                    if c:
                        arrival.setdefault(far[c], []).append(event)
            entry[name] = {
                'rounds_in_which_one_observer_holds_the_whole_block': intact,
                'first_round_in_which_the_block_is_gone': gone,
                'observers_that_held_the_whole_block': reached,
                'observers_that_never_held_it': quiet,
                'largest_number_of_gateways_from_the_start_reached': max(arrival, default=0)}
        out[f'level_{level}'] = entry
    return out


# ------------------------------------------------------------------------------------------- the class register
def klass(plus_2, minus_3):
    """The class of a content: six times its hypercharge, modulo 6."""
    return (3 * minus_3 - 2 * plus_2) % 6


def twist(record):
    """The class that one service carries from the first end of a gateway to the second, from its shared record."""
    da, db, bit = record
    wa = ((da > 0) - (da < 0)) * (abs(da) >= 2)
    wb = ((db > 0) - (db < 0)) * (abs(db) >= 2)
    return (3 * wb - 2 * wa + bit * (3 * (db - 2 * wb) - 2 * (da - 2 * wa))) % 6


def ball(sphere, centre, radius):
    """The observers within ``radius`` gateways of one observer."""
    far = distances_from(sphere, centre)
    return {c for c, d in far.items() if d <= radius}


def class_register():
    """The class of every content against the registers of its gateways, at every service and on every ball."""
    out = {'class_of_a_content': '3 × (loads of port load −3) − 2 × (loads of port load +2), modulo 6',
           'register_of_a_gateway': 'the sum over its services of the class carried from its first end to its '
                                    'second, a function of the shared record of each service',
           'regions': 'the ball of observers within 1 to 4 gateways of every observer, once repair is complete'}
    channels = Counter()
    for level in LEVELS:
        sphere = Sphere(level)
        entry = {}
        for seed in SEEDS:
            first, last, records = run_counts(sphere, seed)
            origin = [klass(a, b) for a, b in zip(*first)]
            na, nb = list(first[0]), list(first[1])
            register = [0] * sphere.gates
            ends = wrong = unequal = 0
            for event, row in enumerate(records):
                for gates in sphere.by_colour:
                    for g in gates:
                        g = int(g)
                        u, v = int(sphere.gu[g]), int(sphere.gv[g])
                        before = (klass(na[u], nb[u]), klass(na[v], nb[v]))
                        da, db = na[u] - na[v], nb[u] - nb[v]
                        if abs(da) >= 2 or abs(db) >= 2:
                            wa = ((da > 0) - (da < 0)) * (abs(da) >= 2)
                            wb = ((db > 0) - (db < 0)) * (abs(db) >= 2)
                            after = (klass(na[u] - wa, nb[u] - wb), klass(na[v] + wa, nb[v] + wb))
                            channels[tuple(sorted(before)), tuple(sorted(after))] += 1
                        if serve_counts(sphere, na, nb, g, event, seed) != row[g]:
                            raise ArithmeticError('the replay of the count law differs from its records')
                        carried = twist(row[g])
                        unequal += (klass(na[v], nb[v]) - before[1] - carried) % 6 != 0
                        unequal += (before[0] - klass(na[u], nb[u]) - carried) % 6 != 0
                        register[g] = (register[g] + carried) % 6
                        for c in (u, v):
                            flux = sum(register[h] if int(sphere.gv[h]) == c else -register[h] for h in sphere.at[c])
                            wrong += (klass(na[c], nb[c]) - origin[c] - flux) % 6 != 0
                            ends += 1
            change = [(klass(a, b) - k) % 6 for a, b, k in zip(*last, origin)]
            regions = differ = 0
            for centre in range(sphere.cells):
                for radius in range(1, 5):
                    inside = ball(sphere, centre, radius)
                    flux = sum((register[g] if int(sphere.gv[g]) in inside else -register[g])
                               for g in range(sphere.gates) if (int(sphere.gu[g]) in inside) != (int(sphere.gv[g]) in inside))
                    differ += (flux - sum(change[c] for c in inside)) % 6 != 0
                    regions += 1
            entry[str(seed)] = {
                'ends_of_services_checked': ends,
                'class_differs_from_start_plus_signed_registers_at': wrong,
                'carried_class_differs_from_the_change_at_an_end_at': unequal,
                'regions_checked': regions, 'class_inside_differs_from_the_registers_on_the_boundary_in': differ,
                'sum_of_all_classes_modulo_six_at_start_and_end': [sum(origin) % 6, sum(klass(a, b) for a, b in zip(*last)) % 6]}
        out[f'level_{level}'] = entry
    out['writes_by_classes_before_and_after'] = {
        f'{b[0]} + {b[1]} -> {a[0]} + {a[1]}': n for (b, a), n in sorted(channels.items())}
    out['every_write_keeps_the_class_sum'] = all((sum(b) - sum(a)) % 6 == 0 for b, a in channels)
    out['writes_that_make_a_conjugate_pair_from_two_contents_of_class_zero'] = sum(
        n for (b, a), n in channels.items() if b == (0, 0))
    out['writes_that_end_in_two_contents_of_class_zero'] = sum(n for (b, a), n in channels.items() if a == (0, 0))
    return out


# ------------------------------------------------------------------------------------------------ witnesses
def run():
    out = {'service': 'write on a contrast of two or more, reading, fair bit for the exchange of whole contents',
           'start': 'every one of the five levels of every observer filled with probability 1/2', 'seeds': list(SEEDS)}
    for level in LEVELS:
        sphere = Sphere(level)
        realized, carried = sphere.rotations_of_closed_paths()
        _, product, inverse, identity = group()
        loops = loops_of_observers(sphere)
        entry = {'observers': sphere.cells, 'gateways': sphere.gates, 'colours_of_gateways': sphere.colours,
                 'charts_carry_the_gateway_port_to_its_partner': bool(carried),
                 'rotations_realized_by_closed_paths_of_gateway_crossings': realized,
                 'loops_of_observers': {
                     'of_five_observers': sum(size == 5 for size, _ in loops),
                     'of_six_observers': sum(size == 6 for size, _ in loops),
                     'by_order_of_the_rotation_around_the_loop': {
                         str(order): sum(o == order for _, o in loops) for order in (1, 2, 3, 5)}},
                 'counts': {}}
        for seed in SEEDS:
            first, last, records = run_counts(sphere, seed)
            drop = sum(2 * (abs(d) - 1) for row in records for record in row for d in record[:2] if abs(d) >= 2)
            squares = sum(x * x for x in first[0] + first[1]) - sum(x * x for x in last[0] + last[1])
            orders = True
            for trial in range(3):
                other, again = run_in_random_order(sphere, seed, len(records), np.random.default_rng([seed, level, trial]))
                orders &= again == records and other == last
            entry['counts'][str(seed)] = {
                'rounds_until_repair_is_complete': len(records),
                'writes': [sum(abs(record[k]) >= 2 for row in records for record in row) for k in (0, 1)],
                'totals_kept': sum(first[0]) == sum(last[0]) and sum(first[1]) == sum(last[1]),
                'fall_of_the_squared_counts': squares, 'equal_to_the_sum_over_the_writes': drop == squares,
                'observers_by_loads_of_port_load_plus_2': [last[0].count(n) for n in range(4)],
                'observers_by_loads_of_port_load_minus_3': [last[1].count(n) for n in range(3)],
                'three_random_orders_of_service_give_the_same_records': bool(orders)}
        if level <= 1:
            records, history, norms = run_contents(sphere, SEEDS[0])
            _, _, counted = run_counts(sphere, SEEDS[0])
            again = run_contents(sphere, SEEDS[0])[1]
            entry['port_readings'] = {
                'seed': SEEDS[0], 'shared_records_equal_to_the_count_law': records == counted,
                'events_of_one_observer': len(history[0]), 'readings': len(norms),
                'reading_probabilities_sum_to_one_within': 1e-12 if max(abs(x - 1) for x in norms) < 1e-12 else r6(
                    max(abs(x - 1) for x in norms)),
                'a_second_run_gives_every_observer_the_same_records': again == history}
        if level == 2:
            _, history, _ = run_contents(sphere, SEEDS[0])
            entry['port_records_one_event_apart'] = {
                'seed': SEEDS[0], 'events_of_one_observer': len(history[0]),
                'covariance_per_direction_of_each_band_of_port_deviations': band_weights(history)}
        out[f'level_{level}'] = entry
    out['one_content_in_an_empty_federation'] = contents_in_an_empty_federation()
    out['class_register'] = class_register()
    return out
