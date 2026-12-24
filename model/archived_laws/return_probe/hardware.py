"""An alternative pentagon detector. Keep both signed filters set across retries."""

from random import Random

from flint import arb, ctx

from ..return_vote.law import dot, unit_axes


def polarizer(command):
    """The circuit only needs a probe projection. No preparation-tag output."""
    port, polarity = command

    def project(beam):
        return polarity * dot(beam, unit_axes()[port])

    return project


def turn(beam, axis):
    # The port generators have equal lengths but are not normalized.
    amplitude = 2 * dot(beam, axis) / dot(axis, axis)
    return tuple(amplitude * n - x for x, n in zip(beam, axis, strict=True))


def balls(random):
    """Enclose two uniform ball points. Iterate to refine any undecided sign."""
    bits = 0
    prefixes = [[], []]
    while True:
        bits += 32
        size = 1 << bits
        with ctx.workprec(bits + 64):
            samples = []
            for prefix in prefixes:
                while True:
                    if prefix:
                        prefix[:] = [(v << 32) + random.getrandbits(32) for v in prefix]
                    else:
                        prefix[:] = [random.getrandbits(bits) for _ in range(3)]
                    beam = tuple(arb(2 * v + 1 - size, 1) / size for v in prefix)
                    radius = dot(beam, beam)
                    if radius > 1:
                        prefix.clear()
                        continue
                    if 0 < radius < 1:
                        samples.append(beam)
                    break
            if len(samples) != 2:
                continue
            yield samples


def agree(random, first, second, mirror=None):
    for pair in balls(random):
        x, y = [(first(beam) ** 2 / dot(beam, beam), beam) for beam in pair]
        if not (x[0] > y[0] or y[0] > x[0]):
            continue
        _, beam = x if x[0] > y[0] else y
        p = first(beam)
        if mirror is not None:
            beam = turn(beam, unit_axes()[mirror])
        product = p * second(beam)
        if 0 not in product:
            return bool(product > 0)


def question(random, left, right, axis, *, rotate):
    """Compare two filters using only binary agreements and a ternary switch."""
    selector = polarizer((axis, 1))
    while True:
        if random.randrange(3) < 2:
            x = agree(random, selector, left)
            y = agree(random, selector, right)
            if x == y:
                return 1 if x else -1
        elif not agree(random, left, right, axis if rotate else None):
            return 0


def layout(desk):
    """Fix the observer and three positions by wiring, before any outcomes."""
    circuits = {}
    for corner in sorted({k[0] for k in desk}):
        jobs = [k for k in desk if k[0] == corner]
        if len(jobs) != 5:
            continue
        outgoing = {desk[k][0]: k for k in jobs}
        observer = min(outgoing)
        # Observer 3 at corner 6 is the named example in Return Vote.
        if corner == 6 and 3 in outgoing:
            observer = 3
        k = outgoing[observer]
        chain = []
        for _ in range(5):
            chain.append(k)
            k = outgoing[desk[k][1]]
        if k != chain[0] or len(set(chain)) != 5:
            raise ValueError("invalid pentagon")
        circuits[corner] = (observer, *chain[1:4])
    return circuits


class Probe:
    def __init__(self, desk, seed, *, rotate=True):
        self.wiring = layout(desk)
        self.seed = seed
        self.rotate = rotate

    def target(self, corner):
        return self.wiring[corner][2]

    def release(self, corner, forward, questions, signs):
        _, left, target, right = self.wiring[corner]
        if forward[left] != target or forward[target] != right:
            raise ValueError("detector lies outside the preparation ports")
        questions[target], signs[target] = self.measure(
            corner, (questions[left], signs[left]), (questions[right], signs[right])
        )
        return True

    def measure(self, corner, left, right):
        stream = Random(f"probe/{self.seed}/{corner}")
        answer = question(
            stream, polarizer(left), polarizer(right), 0, rotate=self.rotate
        )
        return (0, answer) if answer else (1, 1)
