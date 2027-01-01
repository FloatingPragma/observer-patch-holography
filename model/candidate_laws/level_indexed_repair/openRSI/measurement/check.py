"""Exact qubit compatibility certificates and two observer-based design inputs."""
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

ARCHIVE = (Path(__file__).resolve().parents[2] / "experiments/particle_identification"
           / "joint/field_probe_x/reversible_command/continuation/lattice/same_clock"
           / "peer/two_returns/one_unit/priced.json.gz")
I = Q(1), Q(0), Q(1)


def add(*matrices):
    return tuple(map(sum, zip(*matrices)))


def times(t, matrix):
    return tuple(t * x for x in matrix)


def positive(matrix):
    a, b, c = matrix
    return a > 0 and a*c > b*b


def ray(x, flip):
    return times(1/(1+x*x), (x*x, -x, 1) if flip else (1, x, x*x))


def gap(p, q):
    a, b, c = p
    d, e, f = q
    return 1 - a*d - 2*b*e - c*f


def subsets(v):
    return [frozenset(s) for k in range(len(v)+1) for s in combinations(v, k)]


def weights(group, v):
    core = frozenset.intersection(*group)
    extra = frozenset.union(*group) - core
    k = len(next(iter(group))) - len(core)
    assert {core | set(x) for x in combinations(extra, k)} == group
    big = max(1, len(extra))
    quota = big * len(core) + k
    return [Q(2 * (big if i in core else int(i in extra)), 2*quota-1) for i in v]


def syndrome(s, n):
    q = (1 << ((n+1).bit_length()-1)) - 1
    b = 0
    for i in s:
        if i < q:
            b ^= i+1
    return s ^ {b-1} if b else s


def certify(n, bad, centers=None):
    v = range(n)
    sets = subsets(v)
    if not bad:
        return 1
    if centers is None:
        centers = sorted({syndrome(s, n) for s in bad}, key=sorted)
        assert len(centers) <= 2**n // (1 << ((n+1).bit_length()-1))
    remaining = set(bad)
    w = []
    for c in centers:
        group = {s for s in remaining if len(s ^ c) <= 1}
        if group:
            w.append(weights(group, v))
            remaining -= group
    assert not remaining
    h = len(w)
    r = (h+1)//2
    mu = Q(1, 2*n*n+1)
    gamma = Q(1, (1+r*r)**2)
    delta = mu*gamma/(64*r)
    step = delta/(8*n)
    kappa = step**2 / (1+(r+1)**2)**2
    outer = 4/gamma
    coeff = outer + 2*(n-1)/kappa
    bound = Q(n+1, r) + outer + coeff*n/(2*r)
    eta = mu/(8*r*bound)
    eps = eta/n
    p = [ray(Q(j//2+1), j%2) for j in range(2*r)]
    g = [times(Q(1,r), add(times(1-delta, a), times(delta/2, I))) for a in p]
    assert add(*g) == I and all(map(positive, g))
    for j, row in enumerate(w):
        rays = {i: ray(j//2+1+(i+1)*step, j%2) for i in v if row[i]}
        assert all(gap(a, b) >= kappa for a, b in combinations(rays.values(), 2))
        for a in rays.values():
            assert gap(a, p[j]) <= (delta/8)**2
            assert all(gap(a, b) >= gamma/2 for l, b in enumerate(p) if l != j)
        for s in sets:
            t = sum(row[i] for i in s)
            if t <= 1-mu:
                assert positive(add(g[j], *(times(-row[i]/r, rays[i]) for i in s if row[i])))
            else:
                assert 1+mu <= t <= n
                assert ((1-eps)*t/r > (1+eps)/r + outer*(delta+eta+eps)
                        + coeff*(eta+eps)*n/(2*r))
    for s in sets:
        assert all(sum(row[i] for i in s) < 1 for row in w) == all(b - s for b in bad)
    return 2*r + max(sum(bool(row[i]) for row in w) for i in v)


def observer():
    raw = decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == '204a21a33f0e903137dd3d0d0b92cea59dfa109457b04441890f6bbfed4127db'
    labs = json.loads(raw)
    assert [d['sites'][1] for d in labs] == [662999, 1728345]
    patterns = []
    for price, offset, centers in [(2, 30, [{0},{1},{2},{3,5},{6},{4}]),
                                   (9, 38, [{1},{0,7},{3},{2,4,5},{6},{3,7}])]:
        rows = []
        for d in labs:
            for tag, run in d['runs'].items():
                if tag.endswith(str(price)):
                    word = bytes.fromhex(run['words'][str(d['sites'][1])])
                    parts = word.split(bytes(range(3)))
                    assert len(parts) > offset+8
                    assert all(set(x) <= {3,4,5} and len(set(x)) == len(x)
                               for x in parts[:offset+8])
                    rows.append(tuple(len(x)%2 for x in parts[offset:offset+8]))
        assert len(rows) == 16
        sets = subsets(range(8))
        good = {s for s in sets if len({tuple(r[i] for i in sorted(s)) for r in rows}) == 2**len(s)}
        bad = {s for s in sets if s not in good and all(s-{i} in good for i in s)}
        assert all(len(b) >= 2 for b in bad)
        cap = certify(8, bad, centers)
        print(f'+{price}: {len(good)} faces, {len(bad)} minimal exclusions, at most {cap} outcomes')
        patterns.append(good)
    assert {0,2} not in patterns[0] and {0,2} in patterns[1]


if __name__ == "__main__":
    total = 0
    for n in range(1, 5):
        for candidates in subsets([s for s in subsets(range(n)) if len(s) >= 2]):
            if all(not (a <= b or b <= a) for a, b in combinations(candidates, 2)):
                certify(n, candidates)
                total += 1
    print('All patterns on 1 to 4 labels:', total)
    observer()
