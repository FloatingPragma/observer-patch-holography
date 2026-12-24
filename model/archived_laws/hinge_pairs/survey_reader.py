"""Decode two simultaneous switches and certify the comparison of the sharp rows."""

from itertools import combinations

from flint import fmpz_mat, nmod_mat
import numpy as np


def stations(mate, rings):
    """The arms of P are indexed by local lane, grouped by the sender in Q."""
    sites = [[d // 3 for d in cycle] for cycle in rings if len(cycle) == 5]
    inside = sorted(i for group in sites for i in group)
    outside = sorted(set(range(len(mate) // 3)) - set(inside))
    if len(inside) != len(set(inside)) or not outside:
        raise ValueError("Need disjoint stations and a receiving panel")
    arms = [
        [d for d in range(3 * h, 3 * h + 3) if mate[d] // 3 in outside] for h in inside
    ]
    if any(len(x) != 1 for x in arms):
        raise ValueError("Each ring home must hear one outside sender")
    lanes = np.array([a[0] for a in arms])
    groups = (mate[lanes, None] // 3 == outside).astype(int)
    if np.any(groups.sum(axis=0) != 3):
        raise ValueError("Incomplete panel")
    return sites, inside, outside, lanes, groups


def signatures(counts):
    """All allowed noiseless count reports, with no switch labels returned."""
    return np.vstack(
        [np.zeros_like(counts[0]), counts, [a + b for a, b in combinations(counts, 2)]]
    )


def distance(words, noisy):
    return np.count_nonzero(words != noisy[:, None, :], axis=2)


def correct(words, noisy, radius):
    d = distance(words, noisy)
    if np.any((d <= radius).sum(axis=1) != 1):
        raise ValueError("No unique correction")
    return words[d.argmin(axis=1)]


def guarantee(words):
    """Check all allowed words and all supports, independently of fault values."""
    dist = distance(words, words)
    np.fill_diagonal(dist, words.shape[1] + 1)
    i, j = map(int, np.unravel_index(dist.argmin(), dist.shape))
    d = int(dist[i, j])
    if not d:
        raise ValueError("Ambiguous preparation")
    r = (d - 1) // 2
    # Erasing a support leaves every competitor at least d-r > r away.
    supports = 0
    for size in range(r + 1):
        for bad in combinations(range(words.shape[1]), size):
            reduced = np.delete(words, bad, axis=1)
            if np.unique(reduced, axis=0).shape[0] != len(words):
                raise ValueError("Indistinguishable messages")
            supports += 1
    x = words[i].copy()
    a = np.flatnonzero(x != words[j])[: r + 1]
    x[a] = words[j, a]
    if d % 2:
        if not np.array_equal(correct(words, x[None, :], r)[0], words[j]):
            raise ValueError("Expected miscorrection")
    elif distance(words, x[None, :]).min() != r + 1:
        raise ValueError("Expected tie")
    return dict(
        distance=d,
        radius=r,
        supports=supports,
        closest=[i, j],
        beyond="miscorrection" if d % 2 else "tie",
    )


def rank(raw):
    a = raw.reshape(len(raw), -1)
    r = nmod_mat((a % 241).astype(int).tolist(), 241).rank()
    if r < len(raw):
        return fmpz_mat(a.tolist()).rank()
    return r


def decode(sharp, held):
    """Inverse on independent columns. Return the number of presses per site."""
    a = sharp.reshape(len(sharp), -1)
    b = held.reshape(len(held), -1)
    reduced, r = nmod_mat((a % 241).astype(int).tolist(), 241).rref()
    if r != len(a):
        if rank(a) < len(a):
            raise ValueError("Sharp table loses rank")
        raise ValueError("Use a different prime for pivot selection")
    cols = [next(j for j in range(len(a[0])) if reduced[i, j]) for i in range(r)]
    z = fmpz_mat(a[:, cols].T.tolist())
    y = fmpz_mat(b[:, cols].T.tolist())
    answer = z.solve(y)
    if z * answer != y:
        raise ValueError("Bad inverse")
    out = np.array([[int(answer[i, j]) for i in range(r)] for j in range(len(b))])
    if (
        np.any(out < 0)
        or np.any(out.sum(axis=1) != 2)
        or not np.array_equal(out @ a, b)
    ):
        raise ValueError("No nonnegative two-press fit")
    return out


def chart(counts):
    """Finite certificate for the leading centered overlap of the count channels."""
    n = len(counts)
    eye = np.eye(n, dtype=int)
    raw = counts @ counts.T
    if not np.all(np.diag(raw) == raw[0, 0]):
        raise ValueError("Unequal self responses")
    shared = raw - eye * raw[0, 0]
    values = np.unique(shared[shared != 0])
    if len(values) != 1 or values[0] < 1:
        raise ValueError("Expected one positive shared response")
    adj = shared // values[0]
    degree = int(adj[0].sum())
    if not np.all(adj.sum(axis=1) == degree):
        raise ValueError("Unequal numbers of partners")
    other = ((eye + adj + adj @ adj) == 0).astype(int)
    if not np.all(other.sum(axis=1) == 1) or not np.array_equal(other @ other, eye):
        raise ValueError("No unique opposite")
    # In the odd sector A^2 = d. In the even sector away from constants A = -1.
    even, odd = eye + other, eye - other
    signed = adj @ odd
    if (
        not np.array_equal(signed, signed.T)
        or not np.array_equal(adj @ signed, degree * odd)
        or np.any(np.diag(signed))
        or not np.all((adj + eye) @ even == 1)
    ):
        raise ValueError("Uncertified contrast spectrum")
    # G = odd + signed/sqrt(d). G^2=4G, so trace(G)/4 is its rank.
    measured_rank = int(np.trace(odd)) // 4
    if measured_rank != 3 or degree != 5 or not np.array_equal(abs(signed), 1 - even):
        raise ValueError("Does not meet the special anchor test")
    triple = next(
        (
            x
            for x in combinations(range(n), 3)
            if all(signed[i, j] == -1 for i, j in combinations(x, 2))
        ),
        None,
    )
    if triple is None:
        raise ValueError("Missing anchors")
    info = dict(
        self_overlap=int(raw[0, 0]),
        shared=int(values[0]),
        degree=degree,
        all_contrasts=rank(counts[1:] - counts[0]),
        chart_rank=measured_rank,
        anchors=list(triple),
        opposite=other.argmax(axis=1).tolist(),
    )
    return info, odd, signed
