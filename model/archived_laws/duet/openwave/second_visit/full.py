"""Sum the sampler's complete 25 by 25 density matrix with no phase or age reduction."""

from itertools import combinations, product
import json
from pathlib import Path
import numpy as np
from model.candidate_laws.duet.receipts import same

if __package__:
    from . import sample
else:
    import sample

OUT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=3e-12, rtol=0)


def ray(v):
    return np.outer(v, v.conj())


def turns(u, move=False):
    """Recover the sampler's two-hand matrix on all 25 product basis vectors."""
    items = list(product(range(5), repeat=2))
    hands = np.array([[E[i] for i, j in items], [E[j] for i, j in items]])
    sample.turn(hands, np.arange(25), u.conj().T if move else u)
    if move:
        hands = hands[::-1]
    t = np.column_stack([np.kron(a, b) for a, b in zip(*hands)])
    check(t.conj().T @ t, np.eye(25))
    return t


def probes(first, u):
    """Check work and sharp CDFs on a spanning set with deterministic branch inputs."""
    vectors = list(E) + [
        (E[i] + z * E[j]) / np.sqrt(2)
        for i, j in combinations(range(5), 2)
        for z in (1, 1j)
    ]
    assert len(vectors) == 25
    # Select alternating entries in a mixed batch. The single is exchanged at the move.
    rows = np.arange(0, 2 * len(vectors), 2)
    h = int(first)
    before = np.zeros((2, 2 * len(vectors), 5), complex)
    before[:] = E[0]
    before[1 - h, rows] = vectors
    rotated = (u.conj().T if first else u) @ np.array(vectors).T
    filtered = np.stack([w @ rotated for w in sample.WORK])
    work = (abs(filtered) ** 2).sum(axis=1).T
    basis = sample.law.basis(sample.PAIR[h])
    for w in range(3):
        expected = (abs(basis.conj().T @ filtered[w]) ** 2).T / work[:, w, None]
        # Enter the midpoint of each work interval and a fixed grid of tag quantiles.
        q = work[:, :w].sum(axis=1) + work[:, w] / 2
        z = (np.arange(len(rows)) + 0.402712) / len(rows)

        class Tape:
            def __init__(self):
                self.parts = iter((q[:, None], z[:, None]))

            def random(self, shape):
                part = next(self.parts)
                assert part.shape == shape
                return part

        hands = before.copy()
        selected, tags, p, t = sample.move(hands, rows, first, u, Tape())
        assert (selected == w).all()
        check(p, work)
        check(t, expected)
        assert np.array_equal(
            tags, (z[:, None] > np.cumsum(expected, axis=1)).sum(axis=1)
        )
        check(hands[h, rows], basis.T[tags])
        check(hands[:, 1::2], before[:, 1::2])


def split(x, home):
    """The recorded work label is summed. The sharp output is retained."""
    h = sample.PAIR[home]
    for tag in range(5):
        y = np.zeros_like(x)
        for w in sample.WORK:
            a = ray(sample.law.basis(h)[:, tag]) @ w
            k = np.kron(E, a) if home else np.kron(a, E)
            y += k @ x @ k.conj().T
        yield y


def solve(sim, first, inputs):
    settings, cdf, codes, peers, slots, rates, u, post = sample.lottery(sim, first)
    probes(first, u)
    # Before a hold, exit or discarded question, every packet has diagonal
    # ready and wait filters. Sum every mask of the two watched participants.
    stay = np.zeros(625, complex)
    hold = stay.copy()
    stop = {}
    weights = np.diff(np.r_[0, cdf])
    assert (weights > 0).all()
    check(weights.sum(), 1)
    for i, (op, code, p) in enumerate(zip(settings, codes, weights, strict=True)):
        target = slots[:, i]
        actors = sim.actors(op)
        for h, k in enumerate(target):
            assert (
                (sample.PAIR[h] not in actors) if k < 0 else actors[k] == sample.PAIR[h]
            )
        remote = np.prod([q for j, q in enumerate(peers[i]) if j not in target])
        for a, b in product(*[(-1,) if k < 0 else (0, 1) for k in target]):
            f0 = np.ones(5) if a < 0 else rates[0][1][a]
            f6 = np.ones(5) if b < 0 else rates[1][1][b]
            diag = p * ray(np.kron(f0, f6)).ravel()
            if code == sample.QUIET or a == 1 or b == 1:
                stay += diag
            else:
                stay += (1 - remote) * diag
                if code == sample.HOLD:
                    hold += remote * diag
                else:
                    stop.setdefault(int(code), np.zeros(625, complex))
                    stop[int(code)] += remote * diag
    check((stay + hold + sum(stop.values())).reshape(25, 25).diagonal(), 1)
    assert min(stop[sample.MOVE].reshape(25, 25).diagonal().real) > 0
    h = turns(u)
    matrix = np.diag(1 - stay) - np.kron(h, h.conj()) * hold[None, :]
    rhs = np.column_stack([z.ravel() for z in inputs])
    visits = np.linalg.solve(matrix, rhs)
    check(matrix @ visits, rhs)
    transfer = turns(u, True)
    results = []
    for x, v in zip(inputs, visits.T, strict=True):
        channels = {c: (d * v).reshape(25, 25) for c, d in stop.items()}
        check(sum(np.trace(y) for y in channels.values()), np.trace(x))
        # The only omitted link lies on the first refund. On that move
        # the two incoming hands occupy separate sharp sectors.
        out = transfer @ channels[sample.MOVE] @ transfer.conj().T
        check(out, out.conj().T)
        results.append(
            (out, {str(c): float(np.trace(y).real) for c, y in channels.items()})
        )
    return results, post[sample.MOVE]


def panel(sign):
    sim = sample.launch(sign)
    first, _sim = solve(sim, True, [ray(np.kron(*sim.hands[[0, 6]]))])
    refund, causes = first[0]
    check(np.trace(refund), 0.2)
    after = list(split(refund, 1))
    check(np.trace(after[1] + after[2]), 0)
    tags = (0, 3, 4)
    second, _ = solve(_sim, False, [after[j] for j in tags])
    rows = {}
    matrix = np.zeros((5, 5))
    for j, (arrival, stops) in zip(tags, second, strict=True):
        matrix[j] = [float(np.trace(x).real) for x in split(arrival, 0)]
        check(matrix[j].sum(), np.trace(arrival))
        rows[str(j)] = dict(
            per_launch=float(np.trace(after[j]).real),
            second_causes=stops,
            tag_pairs=matrix[j].tolist(),
        )
    check(matrix[0], matrix[3, [3, 1, 2, 0, 4]])
    both = matrix[np.ix_([0, 3], [0, 3])]
    return dict(
        sign=sign,
        first_causes=causes,
        refund_tags=rows,
        informative_per_launch=float(both.sum()),
        agreement=float(both.trace() / both.sum()),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    return [panel(s) for s in (1, -1)]


def verify():
    report = collect()
    assert same(report, json.loads(OUT.read_text()))
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
