"""What reaches the charged position detector with and without recombination?"""

import numpy as np

from . import gap_sign as clock
from .meter import bounds, probability

fork = clock.fork
INPUTS = ("E", "A", "even", "odd", "quarter", "conjugate")
STOPS = ("one", "held", "joined", "marked", "neutral_off")


def inputs(s):
    """E or A is the initial site of the upper after the common B-E swap."""
    v = s.launch()
    columns = [v, clock.route(s, v, (0, 1, 0))]
    columns += [fork.neutral_source(s, t) for t in (-1j, 1j, 1, -1)]
    return clock.route(s, np.column_stack(columns), clock.SWAP_BE)


def detector(s, states):
    """A and E report a single lower with a vacancy. Keep all other results."""
    a, e = (s.owners.index(j) for j in (fork.A, fork.E))
    left = np.array([w[a] == 5 and w[e] == 0 for w in s.words])
    out = np.zeros((len(INPUTS), 4))
    for v in states:
        x = v[left]
        # Include the swapped electric record in each coherent comparison.
        y = v[s.swaps[3][left]]
        for k, ray in enumerate((x, y, (x+y)/np.sqrt(2), (x-1j*y)/np.sqrt(2))):
            out[:, k] += np.sum(abs(ray)**2, axis=0)
    return out.round(10).tolist()


def witness(bank):
    """A principal minor of the partial transpose, from joint probabilities."""
    if len(bank) != 6 or any(len(row) != 4 for row in bank):
        raise ValueError("Expected six launches and four terminal questions")

    def coherence(row):
        a, b, x, y = map(probability, row)
        total = a+b
        if total.a > 1 or x.a > total.b or y.a > total.b:
            raise ValueError("Inconsistent arrival")
        return (x-total/2, y-total/2)

    _, _, plus, minus, quarter, conjugate = map(coherence, bank)
    # F = channel(|E><A|). Read its lower-left element.
    real = (plus[0]-minus[0]-quarter[1]+conjugate[1])/2
    imag = (plus[1]-minus[1]+quarter[0]-conjugate[0])/2
    diag = probability(bank[0][0])*probability(bank[1][1])
    return bounds(diag-real**2-imag**2)


def trial(s):
    launch, hold, _ = clock.instrument(s)
    off = clock.instrument(s, False)[1]
    moved = np.array([w[s.owners.index(fork.A)] == 5 for w in s.words])
    one = launch @ inputs(s)
    held = np.linalg.matrix_power(hold, 3) @ one
    joined = launch @ held
    marked = [launch @ np.linalg.matrix_power(hold, 3) @ (one*flag[:, None])
              for flag in (moved, ~moved)]
    changed = launch @ np.linalg.matrix_power(off, 3) @ one
    results = {}
    for key, states in zip(STOPS, ([one], [held], [joined], marked, [changed]), strict=True):
        bank = detector(s, states)
        results[key] = dict(rates=bank, minor=witness(bank))
    return results


def read(mounted=False):
    links = fork.m.waves.wiring(mounted)
    rows = []
    for f in clock.gap.FIELDS:
        s = fork.with_upper(fork.prepare(links, f, -3-f), f)
        rows.append(dict(field=f, trials=trial(s)))
    return dict(release=fork.m.step.s.RELEASE, manifest_sha256=fork.m.step.PIN,
                archive_sha256=fork.m.step.DIGEST, level=4, seed=fork.m.step.s.SEED,
                detector=[fork.A, fork.E], inputs=list(INPUTS),
                questions=["A", "E", "sum", "quarter"], panels=rows)


if __name__ == "__main__":
    fork.cli(read, __file__)
