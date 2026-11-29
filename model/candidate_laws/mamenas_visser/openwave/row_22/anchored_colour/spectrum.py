"""Integer certificates for the pinned, fully quantum colour intervals."""
from fractions import Fraction as F
from itertools import combinations

DEN = 338
MAX_MARKS = 5
LENGTH = 20


def words(n):
    return [sum(1 << j for j in positions)
            for k in range(min(n, MAX_MARKS) + 1)
            for positions in combinations(range(n), k)]


def column(n, word):
    """All rows of 338 H that act on a word, including marks outside the trial."""
    diagonal = 169 * word.bit_count()
    changes = (word ^ (word >> 1)) & ((1 << (n - 1)) - 1)
    while changes:
        low = changes & -changes
        changes -= low
        diagonal += 169
        yield word ^ (3 * low), -169
    for mask in (1, 1 << (n - 1)):
        diagonal += 144 if word & mask else 25
        yield word ^ mask, -60
    yield word, diagonal


def certify(n, vector):
    basis = words(n)
    if len(vector) != len(basis) or any(type(v) is not int for v in vector):
        raise ValueError("invalid integer preparation")
    amp = dict(zip(basis, vector, strict=True))
    prod = {}
    for w, x in amp.items():
        if x:
            for v, h in column(n, w):
                prod[v] = prod.get(v, 0) + x * h
    norm = sum(x*x for x in vector)
    mean = F(sum(amp.get(w, 0) * y for w, y in prod.items()), DEN * norm)
    variance = F(sum(y*y for y in prod.values()), DEN**2 * norm) - mean**2
    if not 0 <= mean < F(1, 2) or variance < 0:
        raise ValueError("trial outside the proved spectral-gap gate")
    return max(F(0), mean - variance / (F(1, 2) - mean)), mean


def trial(n):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh

    basis = words(n)
    ids = {word: i for i, word in enumerate(basis)}
    rows, cols, values = [], [], []
    for j, word in enumerate(basis):
        for other, val in column(n, word):
            if other in ids:
                rows.append(ids[other])
                cols.append(j)
                values.append(float(val))
    matrix = coo_matrix((values, (rows, cols)), shape=(len(basis), len(basis))).tocsr()
    start = np.zeros(len(basis))
    start[0] = 1
    _, eig = eigsh(matrix, k=1, which="SA", v0=start, tol=3e-14)
    return np.rint(10**10 * eig[:, 0] / eig[0, 0]).astype(np.int64).tolist()


def ground_work(vectors):
    intervals = {0: (F(0), F(0))}
    intervals.update((n, certify(n, vectors[str(n)])) for n in range(1, LENGTH))
    constant = F(25, DEN)
    def join(indices, cost):
        return tuple(cost + sum(intervals[n][k] for n in indices) for k in (0, 1))
    single = join([LENGTH-1], constant)
    pairs = {d: join([d-1, LENGTH-d-1], 2*constant) for d in range(1, 11)}
    return intervals, single, pairs


def harmonic_distance(d, sign):
    """Exact coefficient of alpha² for two pins at 0,d; a single pin has d=20."""
    fixed = {0: F(1)}
    if d != LENGTH:
        fixed[d] = F(sign)
    free = [i for i in range(LENGTH) if i not in fixed]
    a = []
    for i in free:
        neighbours = [(i-1) % LENGTH, (i+1) % LENGTH]
        a.append([F(3*(j == i) - (j in neighbours)) for j in free]
                 + [sum(fixed.get(k, 0) for k in neighbours)])
    for k in range(len(free)):
        diag = a[k][k]
        a[k] = [x / diag for x in a[k]]
        for i in range(len(free)):
            if i != k and a[i][k]:
                coef = a[i][k]
                a[i] = [x - coef*y for x, y in zip(a[i], a[k], strict=True)]
    field = {**fixed, **{n: row[-1] for n, row in zip(free, a, strict=True)}}
    return sum((field[i] - field[(i+1) % LENGTH])**2 + field[i]**2
               for i in range(LENGTH)) / 2


if __name__ == "__main__":
    import gzip
    import json
    from pathlib import Path

    stored = json.loads(gzip.decompress(Path(__file__).with_name("vectors.json.gz").read_bytes()))
    regenerated = {str(n): trial(n) for n in range(1, LENGTH)}
    for n in range(1, LENGTH):
        a, b = certify(n, stored[str(n)])
        c, d = certify(n, regenerated[str(n)])
        if max(a,c) > min(b,d) or d-c >= F(1,10**13):
            raise SystemExit(f"unresolved ground certificate at interval length {n}")
    print(f"19 independent integer ground certificates pass; identical rounded vectors: {stored == regenerated}")
