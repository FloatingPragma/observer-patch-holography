"""Two parallel guides share one source fork. Compare both B counters in both guides."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from . import spin_plan as plan
from .words import Book

BANKS = ((False, False), (True, False), (False, True), (True, True))
CONTRAST = np.array([1., -1., -1., 1.])


class Rails:
    def __init__(self, f, graded=True):
        self.graded = graded
        self.books = [Book(2, n, offers=2) for n in range(3)]
        self.gates = [expm(-1j*plan.COUNT*b.generator(f, graded=graded).toarray())
                      for b in self.books]
        self.outputs = {}
        for i, j in product(range(3), repeat=2):
            if i+j > 2:
                continue
            x, y = [b.occupied[:, 2:4] for b in (self.books[i], self.books[j])]
            self.outputs[i, j] = np.prod(x[:, None]+y, axis=2).ravel()

    def add(self, word, rail):
        """Load the first home from the common fork. Hold both reserve copies coherently."""
        i = 6*rail
        if word & (1 << i):
            raise ValueError("Occupied input")
        sign = (-1)**(word & ((1 << i)-1)).bit_count() if self.graded else 1
        return word | (1 << i), sign

    def rates(self, first, second, *, copy=False):
        """First send the far input through the filled B. Then put the other at home."""
        batches = {}
        for r, s in product(range(2) if first is not None else [None],
                            range(2) if second is not None else [None]):
            word = (12 << 6)+12
            value = 1.
            if s is not None:
                word, sign = self.add(word, s)
                value *= sign*second[s]
                # Exchange the outer homes by three adjacent home transpositions.
                for i in (0, 2, 0):
                    k = i+6*s
                    x, between, y = ((word >> (k+r)) & 1 for r in range(3))
                    if self.graded and (x*y+between*(x+y)) % 2:
                        value *= -1
                    if x != y:
                        word ^= 5 << k
            if r is not None:
                word, sign = self.add(word, r)
                value *= sign*first[r]
            lo, hi = word & 63, word >> 6
            i, j = lo.bit_count()-2, hi.bit_count()-2
            key = i, j, s if copy else None
            if key not in batches:
                batches[key] = np.zeros((len(self.books[i].words), len(self.books[j].words)),
                                        complex)
            batches[key][self.books[i].labels[lo], self.books[j].labels[hi]] += value
        probs = np.zeros(5)
        for (i, j, _), x in batches.items():
            y = self.gates[i] @ x @ self.gates[j].T
            probs += np.bincount(self.outputs[i, j], weights=abs(y.ravel())**2, minlength=5)
        if abs(sum(probs)-1) > 1e-9:
            raise ValueError("Lost a charge sector")
        return probs/sum(probs)

    def series(self, a, b, copy=False):
        return np.array([[self.rates(a if x else None, beta if y else None, copy=copy)
                          for x, y in BANKS] for beta in b])


def sample(forecast):
    a, b, _ = plan.inputs()
    rng = np.random.default_rng(plan.REPLAY_SEED)
    values = np.arange(5)
    results = []
    for row in forecast["rows"]:
        f = row["field"]
        rails = Rails(f)
        rates = rails.series(a, b)
        k = np.array([[rng.multinomial(plan.TRIALS, z) for z in bank] for bank in rates])
        measured = (k @ values @ CONTRAST)/plan.TRIALS
        limits = np.array(row["intervals"])
        passed = ((limits[:, 0] <= measured+plan.BOUND) &
                  (limits[:, 1] >= measured-plan.BOUND))
        exact = rates @ values @ CONTRAST
        altered = Rails(f, graded=False).series(a, b) @ values @ CONTRAST
        copied = rails.series(a, b, copy=True) @ values @ CONTRAST
        results.append(dict(field=f, hits=k.tolist(), values=measured.tolist(),
                            passed=int(sum(passed)), exact=exact.tolist(), copied=copied.tolist(),
                            altered=altered.tolist()))
    return dict(bound=plan.BOUND, seed=plan.REPLAY_SEED, rows=results)
