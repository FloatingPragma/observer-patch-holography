"""An allocation at the relay enabled by a comparison at the sender."""

from dataclasses import dataclass
from itertools import product

import numpy as np

from ...chime import sphere
from . import routes

STARTS = (1, 3, 7, 11)
CASES = tuple(product((0, 1), repeat=2))


@dataclass(frozen=True)
class Relay:
    begin: int
    gate: int
    A: int
    launch: int
    B: int
    receive: int
    relay: int
    local: int
    back: int
    steps: int
    active: int
    reply: int
    unit: int

    @property
    def release(self):
        return self.receive+1

    def markers(self):
        return ((self.A, self.launch, self.back), (self.B, self.receive, self.release))

    def assignment(self, flips):
        return (int(flips[self.begin, self.gate] == self.active),
                int(flips[self.release, self.relay] == self.reply))


def follow(circuit, sums, bits, start, limit, changed=None):
    """Trace a swap of winners, optionally on the other launch's background.

    Every changed input total before reunion differs by a signed unit.
    At the meeting both differences vanish, so the input total agrees.
    """
    n = len(circuit.order)
    t, e = divmod(start, n)
    sign = 1-2*bits[start]
    pending = [t*n+k for k in circuit.after[e]]
    paths = [[(t, h)] for h in circuit.order[e]]
    incoming = {}
    while min(pending) < limit:
        if pending[0] == pending[1]:
            return pending[0]//n, paths, incoming
        j = int(pending[1] < pending[0])
        k = pending[j]
        change = -sign if j else sign
        incoming[k] = change
        m = sums[k]+(changed.get(k, 0) if changed else 0)
        if not 0 <= m+change <= 4:
            raise ValueError('inconsistent reference total')
        # If the larger sum is odd the winner gets the unit.
        # If it is even the previous loser gets it.
        side = int((m+(change > 0)) % 2 != bits[k])
        u, e = divmod(k, n)
        new = circuit.order[e][side]
        if new != paths[j][-1][1]:
            paths[j].append((u, new))
        pending[j] = u*n+circuit.after[e][side]
    return None


def closes(path, end):
    return [(u, h) for (a, h), (b, _) in zip(path, path[1:]+[(end, None)], strict=True)
            for u in range(a, b)]


def candidates(c, words, flips):
    n = len(c.order)
    lower = words[c.ends[0], :, c.slots[0]].T
    sums = (lower//27+lower//9 % 3).ravel().tolist()
    bits = flips.ravel().tolist()
    first = np.empty(c.n, int)
    sides, gates = np.where(c.slots == 0)
    first[c.ends[sides, gates]] = gates
    first = first.tolist()
    for t in STARTS:
        stop = min(len(flips), t+routes.HORIZON+1)
        if stop <= t+3:
            continue
        for e, pair in enumerate(c.order):
            g = t*n+e
            if sums[g] % 2 == 0:
                continue
            base = follow(c, sums, bits, g, n*stop)
            if base is None:
                continue
            end, paths, inc = base
            for j, A in enumerate(pair):
                if len(paths[j]) < 3:
                    continue
                depart = paths[j][1][0]
                origin = closes(paths[j], end)
                other = closes(paths[1-j], end)
                opposite = next((u for u, h in other if h == A), stop)
                previous = next((u for u, h in origin if h == A and u >= depart), stop)
                used = {A}
                for r, B in origin:
                    if B in used:
                        continue
                    used.add(B)
                    if (r <= depart or r+1 >= previous or c.distance[A, B] < 3
                            or any(u <= r and h == B for u, h in other)):
                        continue
                    k = (r+1)*n+first[B]
                    if k not in inc:
                        continue
                    # At exactly one launch setting the relay total is odd.
                    odd = sums[k] % 2
                    alternate = follow(c, sums, bits, k, n*stop, None if odd else inc)
                    if alternate is None:
                        continue
                    rejoin, reply, diff = alternate
                    hits = [(u, s) for s, leg in enumerate(reply)
                            for u, h in closes(leg, rejoin) if h == A]
                    if not hits:
                        continue
                    back, side = min(hits)
                    if back <= r+1 or back > previous or back >= opposite:
                        continue
                    effect = (1-2*bits[k])*(1-2*side)
                    unit = (1-2*bits[g])*(1-2*j)*(1-2*odd)
                    old = int(previous == back)
                    if old+effect*unit != 1-old:
                        continue
                    # A different peer input already changes a local word,
                    # even if no unit moves to A and its closing load agrees.
                    local = min(i//n for i in diff if A in c.order[i % n])
                    yield Relay(t, e, A, depart, B, r, k % n, local, back,
                                int(c.distance[A, B]), bits[g]^(1-odd), bits[k]^(1-old), unit)


def choose(info, c, words, flips):
    vertices = [set(t) for t in info['faces']]

    def separate(z):
        return (all(vertices[z.A].isdisjoint(vertices[h]) for h in c.order[z.relay])
                and all(vertices[z.B].isdisjoint(vertices[h]) for h in c.order[z.gate]))

    return max((z for z in candidates(c, words, flips) if separate(z)),
               key=lambda z: (z.local-z.release, z.steps), default=None)


def table(c, words, flips, z):
    """Reconstruct four lists in both orders. Preserve the observed termination."""
    stop = min(len(flips), z.begin+routes.HORIZON+1)
    out = {}
    for x, y in CASES:
        bits = flips.copy()
        bits[z.begin, z.gate] = z.active if x else 1-z.active
        bits[z.release, z.relay] = z.reply if y else 1-z.reply
        v = words.copy()
        for order, layers in enumerate(c.orders):
            loads = words[:, z.begin, 0]//27
            for t in range(z.begin, stop):
                current = sphere._pass(loads, layers, bits[t])
                if order and not np.array_equal(current, v[:, t]):
                    raise ValueError('different service orders')
                v[:, t] = current
                flags = int((loads == 0).any())+2*int((loads == 2).any())
                if flags != c.flags[t+1]:
                    return None
            if not np.array_equal(loads, words[:, stop-1, 2]//3 % 3):
                return None
        out[x, y] = (v, bits)
    original, settings = out[z.assignment(flips)]
    np.testing.assert_array_equal(original, words)
    np.testing.assert_array_equal(settings, flips)
    np.testing.assert_array_equal(out[0, 0][0], out[0, 1][0])
    active = [out[1, y][0] for y in (0, 1)]
    first = np.flatnonzero((active[0][z.A] != active[1][z.A]).any(axis=1))
    if not len(first) or first[0] != z.local:
        raise ValueError('wrong first local change')
    ref = out[0, 0][0][:, :, 2].astype(int)//3 % 3
    for (x, y), (v, _) in out.items():
        delta = v[:, :, 2].astype(int)//3 % 3-ref
        a = int(v[z.B, z.release, 0])
        if ((a//27+a//9 % 3) % 2 != x or delta[z.B, z.receive] != x*z.unit
                or delta[z.A, z.back] != x*y*z.unit or delta[z.A, z.launch:z.back].any()
                or delta[z.B, z.begin:z.receive].any()):
            raise ValueError('wrong relay response')
    return out


def select(info, tape):
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    z = choose(info, c, words, flips)
    if z is None:
        return 'absent', None, None
    assignments = table(c, words, flips, z)
    if assignments is None:
        return 'termination', None, None
    if any(choose(info, c, *args) != z for args in assignments.values()):
        return 'unstable', None, None
    return z, assignments, z.assignment(flips)
