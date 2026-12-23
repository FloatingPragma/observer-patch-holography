"""Two signs per side: a fast sampler of the records the law makes when left alone.

Left alone, Double Check asks two of the three ways: `agree` at corners and in
a home's retry, `turn` at homes and in a corner's retry. For any sequence of
such questions the kept answers (`records.Kept`) give exactly the same
probability for every next answer as this account:

  every side stores two signs, x for `turn` and z for `agree`;
  a question returns the product of the stored signs it names;
  then, with probability one half, the other sign of every named side is reversed.

`equivalence` checks that statement exactly on small screens by carrying the
full probability over all stored signs through a run. The account fails as
soon as the third way is asked (`experiments.mermin`), so it is a tool for
settling large spheres and no description of the memory.

The generator and the order of its draws are fixed so that the C and the
JavaScript versions give the same journal bit for bit.
"""

import sys

import numpy as np

from .records import Kept, question
from .screen import Screen

M = 0xFFFFFFFF


class Sfc32:
    """Small fast counting generator (Chris Doty-Humphrey), 32-bit operations only."""

    def __init__(self, seed):
        self.a, self.b, self.c, self.d = 0, seed & M, (seed >> 32) & M, 1
        for _ in range(12):
            self.next()

    def next(self):
        t = (self.a + self.b + self.d) & M
        self.d = (self.d + 1) & M
        self.a = self.b ^ (self.b >> 9)
        self.b = (self.c + (self.c << 3)) & M
        self.c = ((((self.c << 21) | (self.c >> 11)) & M) + t) & M
        return t

    def below(self, k):
        return (self.next() * k) >> 32

    def coin(self):
        return self.next() >> 31


class Fast:
    """The law on two stored signs per side. Bits: 0 is 'unchanged', 1 is 'reversed'."""

    def __init__(self, screen, seed):
        self.screen = s = screen if isinstance(screen, Screen) else Screen.icosahedral(screen)
        self.rng = Sfc32(seed)
        self.x = [self.rng.coin() for _ in range(s.n_sides)]
        self.z = [self.rng.coin() for _ in range(s.n_sides)]
        self.n_actors = s.n_corners + s.n_homes
        self.count = 0          # activations so far (an index, not a clock)
        self.journal = []       # (activation, actor, side, retry answer, moved) for failed checks

    def failed(self):
        s = self.screen
        corners = [a for a in s.corners if sum(self.z[e] for e in s.corner_sides[a]) & 1]
        homes = [h for h in range(s.n_homes) if sum(self.x[e] for e in s.home_sides[h]) & 1]
        return corners, homes

    def step(self):
        s, r = self.screen, self.rng
        k = r.below(self.n_actors)
        index = self.count
        self.count += 1
        if k < s.n_corners:
            sides = s.corner_sides[k]
            failed = sum(self.z[e] for e in sides) & 1
            if r.coin():
                for e in sides:
                    self.x[e] ^= 1
            if failed:
                e = sides[r.below(len(sides))]
                answer = self.x[e]
                moved = r.coin()
                self.z[e] ^= moved
                self.journal.append((index, k, e, answer, moved))
        else:
            sides = s.home_sides[k - s.n_corners]
            failed = sum(self.x[e] for e in sides) & 1
            if r.coin():
                for e in sides:
                    self.z[e] ^= 1
            if failed:
                e = sides[r.below(3)]
                answer = self.z[e]
                moved = r.coin()
                self.x[e] ^= moved
                self.journal.append((index, k, e, answer, moved))
        return k

    def settle(self, limit=10**9):
        """Run until no check fails. Return the activations used."""
        s = self.screen
        odd_c = [sum(self.z[e] for e in s.corner_sides[a]) & 1 for a in s.corners]
        odd_h = [sum(self.x[e] for e in s.home_sides[h]) & 1 for h in range(s.n_homes)]
        left = sum(odd_c) + sum(odd_h)
        seen = len(self.journal)
        while left and self.count < limit:
            self.step()
            if len(self.journal) > seen:
                seen = len(self.journal)
                _, k, e, _, moved = self.journal[-1]
                if moved:
                    if k < s.n_corners:
                        for a in s.side_ends[e]:
                            odd_c[a] ^= 1
                            left += 1 if odd_c[a] else -1
                    else:
                        for h in s.side_homes[e]:
                            odd_h[h] ^= 1
                            left += 1 if odd_h[h] else -1
        return self.count


def encode(fast):
    """The journal in the byte format of settle.c."""
    s, out, last = fast.screen, bytearray(), 0
    for index, k, e, answer, moved in fast.journal:
        sides = s.corner_sides[k] if k < s.n_corners else s.home_sides[k - s.n_corners]
        for v in (index - last, k):
            while v >= 0x80:
                out.append((v & 0x7F) | 0x80)
                v >>= 7
            out.append(v)
        out.append(sides.index(e) * 4 + answer * 2 + moved)
        last = index
    return bytes(out)


def decode(data):
    """Entries (activation, actor, slot, answer, moved) of a journal written by settle.c."""
    out, i, index = [], 0, 0
    while i < len(data):
        pair = []
        for _ in range(2):
            v = shift = 0
            while True:
                b = data[i]
                i += 1
                v |= (b & 0x7F) << shift
                shift += 7
                if b < 0x80:
                    break
            pair.append(v)
        index += pair[0]
        byte = data[i]
        i += 1
        out.append((index, pair[1], byte >> 2, (byte >> 1) & 1, byte & 1))
    return out


# ---------------------------------------------------------------------------
# exact comparison with the kept answers on a small screen
# ---------------------------------------------------------------------------
def equivalence(name, steps, seed, questions="law"):
    """Carry the full probability over stored signs through one run of kept answers.

    At every question the stored account must give the kept answer probability
    one when the kept answers settle it, and one half otherwise. Returns the
    number of settled and unsettled questions compared.
    """
    import random

    s = Screen.small(name)
    n = s.n_sides
    rng = random.Random(f"equivalence/{name}/{seed}")
    kept = Kept(n, seed=f"equivalence/{name}/{seed}")
    states = np.arange(1 << (2 * n), dtype=np.int64)       # low n bits: x, high n bits: z
    weight = np.full(len(states), 1.0 / len(states))

    def parity(mask):
        v = states & mask
        out = np.zeros(len(states), np.int64)
        while v.any():
            out ^= v & 1
            v >>= 1
        return out

    settled = unsettled = 0

    def ask(xs, zs):
        nonlocal weight, settled, unsettled
        q = question(turn=xs, agree=zs)
        expect = kept.settled(q)
        answer, fresh = kept.ask(q)
        mask = sum(1 << e for e in xs) | sum(1 << (n + e) for e in zs)
        par = parity(mask)
        p_minus = float(weight[par == 1].sum())
        if expect is None:
            assert fresh and abs(p_minus - 0.5) < 1e-12, (p_minus, xs, zs)
            unsettled += 1
        else:
            assert not fresh and answer == expect
            assert abs(p_minus - (1.0 if answer < 0 else 0.0)) < 1e-12, (p_minus, answer)
            settled += 1
        # condition on the answer that the kept run gave, then apply the reversal with probability one half
        keep = par == (1 if answer < 0 else 0)
        weight = np.where(keep, weight, 0.0)
        weight /= weight.sum()
        flip = sum(1 << (n + e) for e in xs) | sum(1 << e for e in zs)
        moved = np.empty_like(weight)
        moved[states ^ flip] = weight
        weight = 0.5 * weight + 0.5 * moved
        return answer

    for _ in range(steps):
        if questions == "law":
            if rng.random() < 0.5:
                a = rng.choice(s.corners)
                if ask((), s.corner_sides[a]) < 0:
                    ask((rng.choice(s.corner_sides[a]),), ())
            else:
                h = rng.randrange(s.n_homes)
                if ask(s.home_sides[h], ()) < 0:
                    ask((), (rng.choice(s.home_sides[h]),))
        else:   # any product of one way
            sides = tuple(rng.sample(range(n), rng.randint(1, n)))
            if rng.random() < 0.5:
                ask(sides, ())
            else:
                ask((), sides)
    return settled, unsettled


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "journal":
        import hashlib

        f = Fast(int(sys.argv[2]), int(sys.argv[3]))
        used = f.settle()
        data = encode(f)
        assert [(i, k, a, m) for i, k, _, a, m in decode(data)] == [(i, k, a, m) for i, k, _, a, m in f.journal]
        print(used, len(f.journal), hashlib.sha256(data).hexdigest())
        sys.exit(0)
    for name in ("tetrahedron", "bipyramid"):
        for kind in ("law", "any"):
            got = [equivalence(name, 400 if name == "tetrahedron" else 150, seed, kind) for seed in range(3)]
            print(name, kind, "settled and unsettled questions compared:", got, flush=True)
    for level in (0, 1):
        f = Fast(level, 2026122300 + level)
        used = f.settle()
        print(20 * 4**level, "homes settled after", used, "activations,", len(f.journal), "failed checks")
    sys.exit(0)
