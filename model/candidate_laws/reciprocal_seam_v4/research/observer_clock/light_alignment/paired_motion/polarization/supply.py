"""Coherent routing of fixed lower inventory with reciprocal integer accounts."""

from collections import Counter
from itertools import combinations

from .....turn_pairs import wires
from ...... import dynamics
from .......reciprocal_seam.electric import CHARGE_THIRDS, swap_term


def bill(start):
    term = swap_term(5, 0, start)
    if term.left != 0 or term.right != 5:
        raise ValueError("Check lower delivery")
    return int(term.flux**2-start**2)


def price(bias):
    return [bill(x)/dynamics.PHASE_DENOMINATOR for x in bias]


def schedule(n):
    k = n.bit_length()-1
    if n < 2 or 2**k != n:
        raise ValueError("Pad the sorting network to a power of two")
    return [1 << j for j in (*range(k), *reversed(range(k-1)))]


def routes(permutation):
    """Output lanes per input at each stage of the rearrangeable network."""
    n = len(permutation)
    steps = schedule(n)
    if sorted(permutation) != list(range(n)):
        raise ValueError("Each input needs a distinct output")
    if n == 2:
        return [list(permutation)]
    inv = [None]*n
    for i, t in enumerate(permutation):
        inv[t] = i
    # Assign alternating colours around each even input/output cycle.
    side = [None]*n
    for root in range(n):
        if side[root] is not None:
            continue
        side[root] = 0
        todo = [root]
        while todo:
            i = todo.pop()
            for j in (i ^ 1, inv[permutation[i] ^ 1]):
                if side[j] is None:
                    side[j] = 1-side[i]
                    todo.append(j)
                if side[j] == side[i]:
                    raise ValueError("Check alternating colours")
    result = [[None]*n for _ in steps]
    for colour in (0, 1):
        inputs = [i for i in range(n) if side[i] == colour]
        small = routes([permutation[i]//2 for i in inputs])
        for k, i in enumerate(inputs):
            result[0][i] = 2*k+colour
            for row, end in zip(result[1:-1], small, strict=True):
                row[i] = 2*end[k]+colour
            result[-1][i] = permutation[i]
    return result


def line(a, b):
    return (a, -3-a, -3-b, b)


def frozen(required):
    """Stocks of sum minus the required outward reading at the attachment."""
    lowers = max(0, (required+2)//3)
    return [5]*lowers+[1]*(3*lowers-required)


class Supply:
    def __init__(self, terminals, occupied, loops=()):
        n = len(terminals)
        self.terminals = terminals
        self.donors = list(range(n))
        self.stock = {i: 5 for i in range(occupied)}
        self.links = {}
        self.paths = {}
        self.count = n
        self.stages = []

        def nodes(k):
            self.count += k
            return list(range(self.count-k, self.count))

        def cable(i, j, a, b):
            chain = [i, *nodes(3), j]
            self.paths[i, j] = list(zip(chain, chain[1:]))
            self.links.update(zip(self.paths[i, j], line(a, b), strict=True))

        for i in range(n-1):
            hub, leaf = nodes(2)
            for x in (i, i+1, leaf):
                self.links[hub, x] = 0
        for bit in schedule(n):
            start, end = nodes(n), nodes(n)
            for i in range(n):
                if not self.stages:
                    cable(i, start[i], -3 if i < occupied else 0, -2)
                else:
                    cable(self.stages[-1][1][i], start[i], -2, -2)
                for j in (i, i ^ bit):
                    cable(start[i], end[j], -1, -1)
            self.stages.append((start, end))
        self.seats = nodes(n)
        self.tips = []
        ends = {}
        for a, b in loops:
            if a == b or a in ends or b in ends or terminals[a]+terminals[b] != -3:
                raise ValueError("Check complementary terminal fields")
            ends.update({a: -1, b: -2})
        for i, setting in enumerate(terminals):
            cable(end[i], self.seats[i], -2, ends.get(i, 0))
            if setting is not None:
                tip, = nodes(1)
                self.links[self.seats[i], tip] = setting
            else:
                tip = self.seats[i]
            self.tips.append(tip)
        for a, b in loops:
            p = -terminals[a]
            self.links[self.seats[a], self.seats[b]] = p-1
            self.links[self.tips[a], self.tips[b]] = 2-p
        net = wires.ElectricField(self.links, initial=self.links)
        for i, actual in net.divergence().items():
            need = CHARGE_THIRDS[self.stock.get(i, 0)]-actual
            if int(need) != need:
                raise ValueError("Nonintegral field")
            for stock in frozen(int(need)):
                j, = nodes(1)
                self.stock[j] = stock
                self.links[i, j] = need
                i = j
                need += CHARGE_THIRDS[stock]
            if need:
                raise ValueError("Frozen end did not close")
        degree = Counter(x for edge in self.links for x in edge)
        if max(degree.values()) > 3:
            raise ValueError("Too many gateways")
        self.amount = occupied

    def replay(self, seats):
        n = len(self.donors)
        seats = sorted(seats)
        if len(seats) != self.amount:
            raise ValueError("Inventory changed")
        mapping = seats+sorted(set(range(n))-set(seats))
        ends = routes(mapping)
        field = wires.ElectricField(self.links, initial=self.links)
        stock = self.stock.copy()
        changes, moves = [], []

        def check():
            if any(CHARGE_THIRDS[stock.get(i, 0)] != v for i, v in field.divergence().items()):
                raise ValueError("Unbalanced charge")

        def move(i, j):
            term = swap_term(stock.get(i, 0), stock.get(j, 0), field.read(i, j))
            if (term.left, term.right) != (0, 5):
                raise ValueError("A delivery needs a vacancy")
            if term.flux-term.prior_flux != 3:
                raise ValueError("A lower transfer must preserve the flux modulo three")
            field.apply_term(i, j, term)
            stock[j] = stock.pop(i)
            if field.read(j, i) != -term.flux:
                raise ValueError("Missing opposite reading")
            changes.append(int(term.flux**2-term.prior_flux**2))
            moves.append((i, j))

        def send(i, j):
            for a, b in self.paths[i, j]:
                move(a, b)

        check()
        for i, target in enumerate(seats):
            lane, last = i, i
            for (start, end), perm in zip(self.stages, ends, strict=True):
                send(last, start[lane])
                send(start[lane], end[perm[i]])
                lane = perm[i]
                last = end[lane]
            send(last, self.seats[target])
            if self.tips[target] != self.seats[target]:
                move(self.seats[target], self.tips[target])
        check()
        if [i for i, x in enumerate(self.tips) if x in stock] != seats:
            raise ValueError("Wrong detector")
        exact = sum(int(field.read(*k)**2-t**2) for k, t in self.links.items())
        if exact != sum(changes):
            raise ValueError("Unpaid work")
        count = len(moves)
        for i, j in reversed(moves[:]):
            move(j, i)
        if stock != self.stock or sum(changes) or any(field.read(*k) != t for k, t in self.links.items()):
            raise ValueError("A field record survived reversal")
        return dict(numerator=exact, transfers=count, seams=len(self.links))


def controls(bias, closed=True):
    # Two tags per rail, two storage seats and two unused outputs.
    net = Supply([bias[0]]*2+[bias[1]]*2+[None]*4, 3,
                 [(0, 2), (1, 3)] if closed else [])
    words = {}
    for seats in combinations(range(8), 3):
        receipt = net.replay(seats)
        if receipt["numerator"] != sum(bill(net.terminals[i]) for i in seats if i < 4):
            raise ValueError("Wrong terminal price")
        words[seats] = receipt["numerator"]
    reference = words[0, 1, 4]
    return dict(words=len(words), a_filled=reference, add=words[0, 1, 2]-reference,
                remove=words[0, 4, 5]-reference, promote=words[0, 2, 4]-reference,
                initial=int(sum(e**2 for e in net.links.values())), seams=len(net.links))
