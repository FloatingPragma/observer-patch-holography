"""Apply the junction to a binary tree of occupied seats. No sign bit is an input."""

from functools import lru_cache

from . import certificate, junction, transport


@lru_cache(maxsize=2)
def local(repeated):
    """Derive the local phase table by running the bearing paths modulo twenty."""
    z = certificate.units()
    p, q, _ = transport.frames()[0]
    axes = (transport.IDENTITY, p, p if repeated else q)
    phases = {a: certificate.phases(z, a) for a in (p, q)}
    phases[transport.IDENTITY] = (0,)*12
    table = {}
    for branch in "ABC":
        for mask in range(8):
            full = {s for j, s in enumerate("ABC") if mask & (1 << j)}
            word = junction.booking(full, branch, axes)
            residue = set()
            for i in range(12):
                j, x = i, 0
                for a in word:
                    x += phases[a][j]
                    j = a[j]
                if i != j:
                    raise ValueError("A bearing record survived the local command")
                residue.add(x % 20)
            if len(residue) != 1:
                raise ValueError("Not a common phase")
            table[branch, mask] = residue.pop()
    return table


def paths(lo, hi, prefix=()):
    """Masks of the two descendant intervals at each visited splitter."""
    if hi-lo == 1:
        yield prefix
        return
    m = (lo+hi)//2
    left, right = (1 << m)-(1 << lo), (1 << hi)-(1 << m)
    yield from paths(lo, m, prefix+(("B", left, right),))
    yield from paths(m, hi, prefix+(("C", left, right),))


class Tree:
    """Boundary amplitudes of routing through empty internal vertices and a spare seat."""

    def __init__(self, size, charge, *, repeated=False):
        if size < 2 or charge not in (-3, 3):
            raise ValueError("Require a charged guide")
        self.size = size
        self.paths = tuple(paths(0, size))
        self.table = local(repeated)
        self.charge = charge

    def leg(self, word, seat):
        """Remove to the root, or insert along the reversed route, with the seat empty."""
        if not 0 <= seat < self.size or word < 0 or word >> self.size or word & (1 << seat):
            raise ValueError("Require an in-range background with the seat vacant")
        x = 0
        for branch, left, right in self.paths[seat]:
            # On descent the parent has gained one, before the next outgoing transfer.
            b = (word & left).bit_count() % 2
            c = (word & right).bit_count() % 2
            # A is the parent, B and C are the two children.
            before = (b ^ c)+2*b+4*c
            x += self.table["A", before]+self.table[branch, before ^ 1]
        k = self.charge*x % 20
        if k % 10:
            raise ValueError("The route has a non-real phase")
        return int((1j**(k//5)).real)

    def transfer(self, word, i, j):
        """An ordinary vacancy move from i to j. Preserve every spectator."""
        if not word & (1 << i) or word & (1 << j):
            raise ValueError("Require source and vacancy")
        blank = word ^ (1 << i)
        return blank | (1 << j), self.leg(blank, i)*self.leg(blank, j)

    def swap(self, word, i, j, phase=1):
        """Send i to the spare, then j to i, then the spare to j. Skip empty donors."""
        if i == j or abs(abs(phase)-1) > 1e-10:
            raise ValueError("Require distinct seats and a unit phase")
        value = 1
        loaded = bool(word & (1 << i))
        if loaded:
            word ^= 1 << i
            value *= self.leg(word, i)
        if word & (1 << j):
            word, gain = self.transfer(word, j, i)
            value *= gain*phase.conjugate()
        if loaded:
            value *= self.leg(word, j)*phase
            word |= 1 << j
        return word, value
