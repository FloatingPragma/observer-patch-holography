"""Six-station interferometer. Propagate powers of the unknown exchange phase."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

from flint import acb, arb, ctx
import numpy as np

from . import amplitude

EDGES = ((2, 3), (2, 1), (2, 5), (3, 4), (0, 1))
LAYERS = ((0,), (1, 3), (2, 4))
CHARGE = (0, 1, 1, 1, 0, -3)
LATE = (11, 14)
CONTROLS = (1 + 0j, -1 + 0j, 1j, 0.6 - 0.8j)


def representatives():
    """Neutral is distinguished. Quotient only by a simultaneous permutation of 1,2,3."""
    for w in product(range(1, 5), repeat=4):
        colours = [k for k in dict.fromkeys(w) if k != 4]
        if colours == list(range(1, len(colours) + 1)):
            yield w


def launch(interior):
    a, b, c, d = interior
    return (5, a, b, c, 5, d), (CHARGE[b] + 3, 0, 0, 0, 0)


def negative(w):
    return tuple(i for i, x in enumerate(w) if x == 5)


def evolve(terms, j, gate, idle):
    """Propagate the amplitude, the crossing exponent and three optional answer bits."""
    active = LAYERS[j % 3]
    for k in active:
        i, h = EDGES[k]
        out = defaultdict(acb)
        for (w, f, power, tag), value in terms.items():
            a, b = w[i], w[h]
            stay, hop = gate(a, b, f[k])
            out[w, f, power, tag] += value * stay
            if a == b:
                continue
            word, fields = list(w), list(f)
            word[i], word[h] = b, a
            fields[k] += CHARGE[b] - CHARGE[a]
            shift = 0
            if k == 2 and 5 in w[3:5]:
                shift = int(a == 5) - int(b == 5)
            out[tuple(word), tuple(fields), power + shift, tag] += value * hop
        terms = out
    result = {}
    for (w, f, power, tag), value in terms.items():
        if j in (1, 2, 3) and w[(4, 0, 2)[j - 1]] == 5:
            tag |= 1 << (j - 1)
        result[w, f, power, tag] = value * idle(sum(e * e for k, e in enumerate(f) if k not in active))
    return result


def group(terms, mask=0):
    """Coherently forget every question that was never asked."""
    vectors = defaultdict(lambda: defaultdict(acb))
    for (w, f, power, tag), z in terms.items():
        vectors[w, f, tag & mask][power] += z
    return vectors


def polynomial(vectors, test, degree):
    """Probability as Re sum c[k] exp(i k phi). No input phase is assumed."""
    row = [acb(0) for _ in range(degree + 1)]
    for (w, _, _), v in vectors.items():
        if test(w):
            for m, z in v.items():
                row[0] += abs(z) ** 2
                for n, b in v.items():
                    if n > m:
                        row[n - m] += 2 * z.conjugate() * b
    return row


def floating(values):
    for line in values:
        for x in line:
            if not x.rad() < arb("1e-14"):
                raise ValueError("Increase working precision")
    return np.array(values, complex)


@dataclass(frozen=True)
class Calibration:
    early: np.ndarray
    pair: np.ndarray
    late: np.ndarray
    crossing: np.ndarray

    @property
    def response(self):
        delta = self.pair[:4, 1] - self.pair[4:, 1]
        return np.column_stack((delta.real, -delta.imag))

    def predict(self, phase):
        return (self.pair @ [1, phase]).real, (self.late @ (phase ** np.arange(self.late.shape[1]))).real


def returning(free, gate, idle):
    """Keep the side detection at six. Bit zero asks for the partner, bit one retains count three."""
    split = {(w, f, m, tag | int(w[3] == 5)): a for (w, f, tag), v in free.items()
             if w[5] == 5 for m, a in v.items()}
    for j in range(6, 11):
        split = evolve(split, j, gate, idle)
    ends = {k: v for k, v in split.items() if negative(k[0]) == (0, 4)}
    if any(power != (tag & 1) for w, fields, power, tag in ends):
        raise ValueError("The partner fails to select the interchange")
    return ends


def interchange(terms, gate, idle):
    ends = returning(group(terms, 2), gate, idle)
    unmarked, marked, extra, both = [polynomial(group(ends, m), lambda w: True, 1) for m in range(4)]
    exchanged = polynomial(group({k: v for k, v in ends.items() if k[3] & 1}), lambda w: True, 1)
    if not (unmarked[1].real > arb("0.000398") and exchanged[0].real > arb("0.000908")):
        raise ValueError("Check full-route margins")
    if not (marked[1] == exchanged[1] == 0 and abs(unmarked[0] - marked[0]) < arb("1e-25")):
        raise ValueError("The partner mark failed to remove the interference")
    if not (extra[1].real > arb("0.000852") and both[1] == 0):
        raise ValueError("Check count-three correction")
    return floating([unmarked, marked, exchanged, extra, both])


def prices():
    @lru_cache(maxsize=None)
    def idle(price):
        return acb(0, -arb(price) / 108).exp()

    @lru_cache(maxsize=None)
    def gate(a, b, e):
        if a == b:
            return idle(e * e), acb(0)
        return amplitude.coefficient([e], [e + CHARGE[b] - CHARGE[a]])

    return gate, idle


@lru_cache(maxsize=64)
def calibrate(interior):
    with ctx.workprec(144):
        gate, idle = prices()

        word, fields = launch(interior)
        terms = {(word, fields, 0, 0): acb(1)}
        early, pair, late = [], [], []
        for j in range(max(LATE)):
            terms = evolve(terms, j, gate, idle)
            free = group(terms)
            if j == 5:
                crossing = interchange(terms, gate, idle)
            if j < 7:
                if any(len(v) != 1 for v in free.values()):
                    raise ValueError("The exchange phase could enter at an earlier stop")
                p = [arb(0)] * 6
                for (w, _, _), v in free.items():
                    value, = v.values()
                    for i in negative(w):
                        p[i] += abs(value) ** 2
                early.append([acb(x) for x in p])
            elif j == 7:
                for mask in range(8):
                    pair.append(polynomial(group(terms, mask), lambda w: negative(w) == (2, 5), 1))
                if any(abs(x[1]) > arb("1e-25") for x in pair[4:]):
                    raise ValueError("A marked alternative still carries the phase")
                # A count-two mark and no count-three mark suffice for the sign.
                if not (pair[1][1] - pair[5][1]).real < arb("-0.00315"):
                    raise ValueError("Sign margin failed")
                cols = [line[1] for line in pair[:4]]
                xx = sum(z.real**2 for z in cols)
                yy = sum(z.imag**2 for z in cols)
                xy = sum(z.real * z.imag for z in cols)
                margin = arb("0.0013")**2
                if not (xx > margin and (xx - margin) * (yy - margin) > xy**2):
                    raise ValueError("The two phase components are unresolved")
            if j + 1 in LATE:
                for i in range(6):
                    late.append(polynomial(free, lambda w: w[i] == 5, 4))
                late.append(polynomial(free, lambda w: negative(w) == (0, 4), 4))
            if j >= 7:
                terms = {(w, f, m, tag): a for (w, f, tag), v in free.items() for m, a in v.items()}
        return Calibration(floating(early).real, floating(pair), floating(late), crossing)
