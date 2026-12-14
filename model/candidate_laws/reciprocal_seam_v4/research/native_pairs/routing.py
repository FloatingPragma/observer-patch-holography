"""Book by cable occupation count. Keep the two orbit endpoints coherent."""

from itertools import product

import networkx as nx

from ....reciprocal_seam.electric import ElectricField, swap_term
from ..turn_pairs.wires import Array


def layout(f):
    a = Array(5)
    body = []
    tails = []
    for j in (0, 1):
        home, tip = ("home", j), ("tip", j)
        ports = []
        for i in (0, 1):
            link = ("feed", 2*j+i)
            ports.append(((a.readers[2*j+i], link), (link, home)))
        body.append(ports)
        tails.append((home, tip))
    wires = [*a.paths.values(), *body[0], *body[1]]
    initial = {edge: v for pair in wires for edge, v in zip(pair, (-1, -2), strict=True)}
    initial.update(dict(zip(tails, (f, -3-f), strict=True)))
    edges = [*initial, *(e for fork in a.forks for e in fork)]
    if max(dict(nx.Graph(edges).degree()).values()) > 3:
        raise ValueError("Exceeded the gateway budget")
    return a, body, tails, edges, initial


def book(a, body, tails, word):
    if len(word) != 5 or any(k not in (0, 1) for k in word):
        raise ValueError("Five binary seats are required")
    mask = list(word)
    for i in (0, 2):
        mask[i:i+2] = sorted(word[i:i+2], reverse=True)
    path = [e for k in a.selected(mask) for e in a.paths[k]]
    for j in (0, 1):
        home, tip = word[2*j:2*j+2]
        if home or tip:
            path.extend(body[j][0])
        if tip:
            path.append(tails[j])
        if home and tip:
            path.extend(body[j][1])
    return path


def cycle(f, word, other):
    """Deliver, take one possible release transition, undo the final word's booking."""
    a, body, tails, edges, initial = layout(f)
    start, stop = [book(a, body, tails, w) for w in (word, other)]
    seats = [*tails[0], *tails[1], a.readers[-1]]
    hot = set(a.donors[:sum(word)])
    cold = hot.copy()
    field = ElectricField(edges, initial=initial)
    before = field.divergence()
    excess = [0]

    def move(left, right):
        if left not in hot or right in hot:
            raise ValueError("A delivery needs an empty destination")
        old = field.read(left, right)
        term = swap_term(5, 0, old)
        field.apply_term(left, right, term)
        if term.flux != -field.read(right, left):
            raise ValueError("Unmatched electric copies")
        excess.append(excess[-1]+int(term.flux**2-old**2))
        hot.remove(left)
        hot.add(right)

    def verify(w):
        if hot != {v for v, bit in zip(seats, w, strict=True) if bit}:
            raise ValueError("Delivery to the wrong address")
        after = field.divergence()
        for v in after:
            if after[v]-before[v] != -3*(int(v in hot)-int(v in cold)):
                raise ValueError("Charge appeared at a staging holder")
        bill = sum(int(field.read(*k))**2 for k in edges)
        if bill-sum(z*z for z in initial.values()) != excess[-1]:
            raise ValueError("An idle field is missing")
        return [int(field.read(*k)) for k in tails]

    for e in start:
        move(*e)
    incoming = verify(word)
    first = excess[-1]
    for j in (0, 1):
        i = 2*j
        if sum(word[i:i+2]) != sum(other[i:i+2]):
            raise ValueError("An isolated release cannot change the stock count")
        if word[i] != other[i]:
            move(*tails[j][::1 if word[i] else -1])
    outgoing = verify(other)
    last = excess[-1]
    for x, y in reversed(stop):
        move(y, x)
    if hot != cold or excess[-1] or any(field.read(*e) != initial.get(e, 0) for e in edges):
        raise ValueError("A path record survived")
    return dict(word=word, other=other, edges=len(edges), peak=max(excess), low=min(excess),
                incoming=incoming, outgoing=outgoing, before=first, after=last)


def census(f):
    rows = []
    for word in product((0, 1), repeat=5):
        for u, v in product({word[:2], word[:2][::-1]}, {word[2:4], word[2:4][::-1]}):
            rows.append(cycle(f, word, u+v+word[4:]))
    return sorted(rows, key=lambda x: (x["word"], x["other"]))
