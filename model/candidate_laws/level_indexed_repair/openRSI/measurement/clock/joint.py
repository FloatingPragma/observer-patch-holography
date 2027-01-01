"""Two independent preparations. Exhaustive comparison of private and public answers."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("prepare.py")))
J = P["J"]
B = run_path(str(P["QUARTER"] / "joint_answers/balance/body.py"))
V = (2, 5, 6, 1, 7)
G = ((1, -1, 1, 1, 0),
     (-1, 1, 1, 1, 0),
     (1, 1, 1, -1, 0),
     (1, 1, -1, 1, 0),
     (0, 0, 0, 0, 1))
ROT = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
AXES = (0, 1, 2, 4, 7)
TICKETS = list(product(V, range(8)))


def sign(x):
    return (-1)**x.bit_count()


def transformed(v, r):
    z, a, b = r
    i = V.index(v)
    swap = (a != z, b != z, False)[i//2]
    return z, V[i ^ int(swap)]


def label(weights, index):
    assert sum(weights) == 4 and min(weights) >= 0 and max(weights) <= 2
    return next(k for k in range(4) if sum(weights[:k+1]) > index)


def private(first, second):
    v, x = first
    w, y = second
    g = G[V.index(v)]
    values = [1-sign(x)*sign(y)*s*g[V.index(u)] for s, u in
              (transformed(w, r) for r in ROT)]
    return label(values, x % 4), int(x % 2 < values[0])


def local(answer, second, k):
    w, y = second
    values = [1-answer*sign(y)*s*sign(k & u)
              for s, u in (transformed(w, r) for r in ROT)]
    return label(values, y % 4)


def coordinates(means):
    z, ell, r, _, m, _, _, n = means
    return z, (ell-r)+(m-n), (ell-r)-(m-n)


def target(u, v, visibility):
    return tuple((1-visibility*(s*u[0]*v[0]+(a*u[1]*v[1]+b*u[2]*v[2])/6))/4
                 for s, a, b in ROT)


def identities():
    # 8 w = C (z, sqrt(6) a, sqrt(6) b), in the order V.
    c = ((1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (4, 0, 0))
    for i, j in product(range(3), repeat=2):
        val = sum(c[h][i]*G[h][k]*c[k][j] for h, k in product(range(5), repeat=2))
        assert val == ((24, 4, 4)[i] if i == j else 0)
    for r, (i, v) in product(ROT, enumerate(V)):
        s, u = transformed(v, r)
        assert tuple(s*t for t in c[V.index(u)]) == tuple(t*d for t, d in zip(c[i], r))
    for v, w in product(V, repeat=2):
        assert sum(s*G[V.index(v)][V.index(u)] for s, u in
                   (transformed(w, r) for r in ROT)) == 0
    assert all(private(t, t)[1] == 0 for t in TICKETS)


def split_test(left, right, buyer):
    """The reply uses one sign and the first split bit from B."""
    # Integer weights count the two equiprobable choices on A.
    total, nearest, missing = 0, 0, 0
    for v, x in right:
        b = buyer[v, x, 0]
        if v & 1:
            total += b * (left[0]-left[1])
        else:
            total -= b * 2 * left[2]
        nearest += sum(w*left[k]*buyer[v, x, k] for k, w in enumerate((5, 5, 2)))
        missing += b * left[0]
    return (F(total, 2*len(right)), F(nearest, 12*len(right)), F(missing, len(right)))


def same_input(lab, pools, buyer):
    """Fixed straight setting 0 on B, complete archived buyer tape."""
    records = lab["records"]
    root = str(lab["root"])
    first = str(lab["cells"][0]["v"])
    assert (7, 4) in pools[1] and (6, 4) in pools[2]
    assert records["7400"][root] == records["6400"][root]
    assert [int(records[k][first][:2], 16) >> 3 for k in ("7400", "6400")] == [7, 5]
    books = [Counter(records[f"{v}{x}00"][root] for v, x in pools[i]) for i in (1, 2)]
    assert books[0] == books[1] and len(books[0]) == 8
    left = [sum(buyer[v, x, k] for v, x in pools[1]) for k in range(3)]
    hits = [(1-split_test(left, pools[i], buyer)[0]/len(pools[1]))/2 for i in (1, 2)]
    assert hits == [F(5, 32), F(5, 8)]


def trial(lab, pools):
    decoded, buyer = P["read"](lab)
    same_input(lab, pools, buyer)
    samples = []
    for k in B["POLES"]:
        for pool in (pools[k], J["SRC"]["opposite"](pools[k])):
            _, means, ok, norm = P["compare"](decoded, buyer, pool)
            assert ok and norm == 1
            samples.append(([decoded[t] for t in pool], coordinates(means)))
    outside = [(v, x) for v, x in TICKETS if (v, sign(x)) in {(2, 1), (5, -1)}]
    _, means, ok, norm = P["compare"](decoded, buyer, outside)
    assert ok and norm == F(8, 3) and coordinates(means) == (0, 4, 0)
    assert not any(private(a, b)[1] for a, b in product(outside, repeat=2))
    table = {(a, b): private(a, b) for a, b in product(TICKETS, repeat=2)}
    reply = {(k, s, b): local(s, b, k) for k, s, b in product(AXES, (-1, 1), TICKETS)}
    signs = {u: [sum(buyer[v, x, k] for v, x in pool) for k in range(3)]
             for pool, u in samples}
    assert len(signs) == 12
    errors = []
    for (left, u), (right, t) in product(samples, repeat=2):
        actual, nearest, missing = split_test(signs[u], right, buyer)
        actual, nearest, missing = (s/len(left) for s in (actual, nearest, missing))
        z, ell, r = (F(k, len(left)) for k in signs[u])
        p, q, h = (F(k, len(right)) for k in signs[t])
        assert actual == r*h/2+(z-ell)*(p-q)/4 and missing == z*p
        assert actual-nearest == (r*h+(z-ell)*(p-q)/3)/8
        errors.append(abs(actual-nearest)/2)
        n = len(left)*len(right)
        counts, hits = Counter(), 0
        for a, b in product(left, right):
            j, bit = table[a, b]
            counts[j] += 1
            hits += bit
        predicted = target(u, t, F(3, 8))
        assert tuple(F(counts[j], n) for j in range(4)) == predicted
        assert F(hits, n) == 2*predicted[0]
        local_counts = Counter()
        for k in AXES:
            answers = Counter(buyer[v, x, k] for v, x in left)
            for (s, freq), b in product(answers.items(), right):
                local_counts[reply[k, s, b]] += freq*(1 if k == 0 else 2)
        assert tuple(F(local_counts[j], 9*n) for j in range(4)) == target(u, t, F(1, 3))
    assert max(errors) == F(1, 16)
    return len(samples)**2


def check():
    identities()
    pools = J["pools"]()
    assert len(B["identity"](pools)) == 6
    labs = J["SRC"]["A"]["archive"]()
    assert [lab["root"] for lab in labs] == [1028, 32674306, 32674306]
    assert [trial(lab, pools) for lab in labs] == [144]*3
    same, opposed = F(5, 32), F(11, 32)
    assert 2*opposed-same == F(17, 32) and 2*same-opposed == F(-1, 32)
    assert (1-3*F(1, 3)) == 0
    print("3 mounts x 144 pairs. Contrasts 3/8 and 1/3. Binary witness 17/16 or -1/16.")
    print("One disclosed split bit. Sharp worst error in probability 1/16.")


if __name__ == "__main__":
    check()
