"""Two enquiries with one public bit between them. The repair uses only real directions."""

from random import Random

from flint import ctx

from ..return_vote.law import dot
from .biased import normalized, vector
from .binary import port, sign, compare
from .hardware import Probe

SEEDS = range(23127001, 23127513)
ARMS = ("ordinary", "repeat", "repeat_reset", "cross", "cross_reset")


def equalize(u, v):
    """Common axial level and opposite transverse directions on the bisecting line."""
    north = ((1 + u[1]) * (1 + v[1])).sqrt()
    south = ((1 - u[1]) * (1 - v[1])).sqrt()
    h = (north - south) / (north + south)
    radius = (1 - h * h).sqrt()
    a, b = normalized((u[0], u[2])), normalized((v[0], v[2]))
    # Difference and perpendicular sum give the same unoriented line.
    # Choose the better conditioned of them, including the coincident cases.
    if float(dot(a, b)) > 0:
        i, j = normalized((a[1] + b[1], -a[0] - b[0]))
    else:
        i, j = normalized((a[0] - b[0], a[1] - b[1]))
    x, z = radius * i, radius * j
    return (x, h, z), (-x, h, -z)


def interrogate(random, u, v, axis):
    def pole(r):
        return sign(r[axis])

    def turned(r):
        return v(tuple(x if j == axis else -x for j, x in enumerate(r)))

    while True:
        if random.randrange(3) < 2:
            x, y = compare(random, pole, u), compare(random, pole, v)
            if x == y:
                return 1 if x else -1
        elif not compare(random, u, turned):
            return 0


def repair(left, right, parallel):
    if not parallel:
        return ((0, 1, 0), (0, -1, 0))
    return equalize(vector(left), vector(right))


FOLLOW = ("sample", "sample_reset", "book", "book_reset")
FRESH = range(23129001, 23129513)


class Memory(Probe):
    def __init__(self, desk, seed, arm):
        super().__init__(desk, seed)
        self.arm = arm

    def measure(self, corner, left, right):
        first = Random(f"first/{self.seed}/{corner}")
        choice = interrogate(first, port(left), port(right), 1)
        outcome = 1 if choice else -1
        if self.arm.endswith("reset") and choice:
            a, b = (0, choice, 0), (0, choice, 0)
        else:
            with ctx.workprec(256):
                a, b = repair(left, right, outcome == 1)

        def use(memory):
            def bit(r):
                if ctx.prec > 256:
                    raise ArithmeticError("insufficient stored precision")
                return sign(dot(r, memory))

            return bit

        second = Random(f"later/{self.seed}/{corner}")
        if self.arm in FOLLOW:
            while True:
                q = second.randrange(12)
                probe = port((q, 1))
                if compare(second, probe, use(a)) and compare(second, probe, use(b)):
                    return q, outcome
        repeat = self.arm.startswith("repeat")
        result = interrogate(second, use(a), use(b), int(repeat))
        return {1: 0, -1: 1, 0: 2}[result], outcome
