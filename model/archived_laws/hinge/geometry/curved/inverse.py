"""Recover the common forecast independently from each author's short packet prefix."""

from fractions import Fraction as F
from collections import deque
import sympy as sp

HOMES = range(20)


def frame(g):
    faces = {}
    for (a, _), pair in g.items():
        faces.setdefault(a, []).append(pair)
    assert (
        len(g) == 60
        and len(faces) == 12
        and all(len(row) == 5 for row in faces.values())
    )
    assert all(g[b, a] == (j, i) for (a, b), (i, j) in g.items())
    parent = {0: None}
    todo = deque([0])
    while todo:
        c = todo.popleft()
        for d in sorted(y for x, y in g if x == c):
            if d not in parent:
                parent[d] = c
                todo.append(d)
    links = [tuple(g[c, d]) for c, d in parent.items() if d is not None]
    B = sp.zeros(20, len(links))
    for k, (i, j) in enumerate(links):
        B[i, k] = B[j, k] = 1
    C = sp.zeros(20)
    for i, j in g.values():
        C[j, i] = 1 if i < j else -1
    for c in reversed(parent):
        if parent[c] is not None:
            i, j = g[c, parent[c]]
            if sp.prod(C[b, a] for a, b in faces[c]) < 0:
                C[j, i] *= -1
                C[i, j] *= -1
    assert all(sp.prod(C[j, i] for i, j in ring) == 1 for ring in faces.values())
    assert C**4 + 7 * C**2 + 6 * sp.eye(20) == sp.zeros(20)
    return C, links, B


def setup(g):
    C, links, B = frame(g)
    adj = [sorted(j for i, j in g.values() if i == h) for h in HOMES]
    powers = [C**k for k in range(4)]
    info = {}
    rows = list(B.T.rref()[1])
    inverse = B[rows, :].inv()
    for h in HOMES:
        channels = []
        for i in adj[h]:
            channels.append((i, 4))
        for a, i in enumerate(adj[h]):
            channels.append((next(k for k in adj[i] if k != h), 4 if a == 0 else 2))
        mat = sp.Matrix.vstack(
            *(powers[t][i, :] for i, n in channels for t in range(n))
        )
        assert abs(mat.det(method="domain-ge")) == 6
        info[h] = (mat.inv(method="DM"), channels)
    return C, links, B, adj, rows, inverse, info


def read(h, count, visible, setup):
    C, links, B, adj, rows, L, info = setup
    inv, channels = info[h]

    def sign(x):
        assert x
        return 1 if x > 0 else -1

    def series(v):
        return [F(x, 3**t) for t, x in enumerate(v, 1)]

    incoming = {i: [count] + series(v[:4]) for i, v in visible.items()}
    own = [sum(t) / 3 for t in zip(*incoming.values(), strict=True)]
    own[0] = F(count)
    means = {}
    phase = {h: 1}
    for a, i in enumerate(adj[h]):
        z = sign(incoming[i][1])
        phase[i] = z * int(C[h, i])
        back = [abs(incoming[i][1])] + [
            z * (incoming[i][t] - 2 * own[t]) for t in range(3)
        ]
        means[i] = [(z * incoming[i][t + 1] + back[t]) / 2 for t in range(4)]
        k, n = channels[3 + a]
        extra = [means[i][0]] + series(visible[i][4:])
        w = sign(extra[1])
        phase[k] = phase[i] * w * int(C[i, k])
        ret = [abs(extra[1])] + [w * (extra[t] - 2 * means[i][t]) for t in range(n - 1)]
        means[k] = [(w * extra[t + 1] + ret[t]) / 2 for t in range(n)]
    rhs = []
    for i, n in channels:
        m = means[i]
        p = [m[0], 3 * m[1]]
        if n == 4:
            p.extend((F(9, 2) * (m[2] - m[0]), F(27, 4) * (m[3] - 3 * m[1])))
        assert all(a.denominator == 1 for a in p)
        rhs.extend(phase[i] * int(v) for v in p)
    v = inv * sp.Matrix(rhs)
    assert all(z.is_Integer and 3 <= abs(z) <= 6 for z in v)
    start = [abs(int(z)) for z in v]
    f = L * sp.Matrix([start[j] - 3 for j in rows])
    assert set(f) <= {0, 1} and B * f == sp.Matrix([n - 3 for n in start])
    changed = {tuple(sorted(e)) for e, x in zip(links, f, strict=True) if x}
    signs = {
        (i, j): sign(int(v[i])) * sign(int(v[j])) * int(C[j, i])
        for i in HOMES
        for j in adj[i]
    }
    opening = {
        (i, j): c * (-1 if (i, j) in changed else 1)
        for (i, j), c in signs.items()
        if i < j
    }
    return opening


def head(book, h, public):
    # Only listen after the sixth end marker. Do not read a sign, vote or deposit.
    edges = public[3][h]
    markers = 0
    for offset, (_, ((p, _),)) in enumerate(book, 1):
        markers += int(p == 9)
        if markers == 6:
            break
    words = {i: [] for i in edges}
    for s in range(offset, len(book), 6):
        (i, j), _ = book[s]
        if j != h or len(words[i]) == (8 if i == edges[0] else 6):
            continue
        v = 0
        for ab, ((p, sign),) in book[s : s + 6]:
            assert ab == (i, j)
            v = v * 12 + p * sign
        words[i].append(v)
        if sum(map(len, words.values())) == 20:
            return words, s + 6
    raise ValueError("missing copies")


def predict(h, journal, public):
    """The only data input to the integer forecast is one local prefix."""
    words, at = head(journal, h, public)
    assert (words, at) == head(journal[:at], h, public)
    C, tree, _, adj, *_ = public
    m2, m4 = [F(sum(z[t - 1] for z in words.values()), 3 ** (t + 1)) for t in (2, 4)]
    count = (24 * m2 - 27 * m4) / 13
    assert count.denominator == 1 and 3 <= count <= 5
    original = read(h, int(count), words, public)
    tree = {tuple(sorted(e)) for e in tree}
    phase = {h: 1}
    while len(phase) < 20:
        size = len(phase)
        for i in list(phase):
            for j in adj[i]:
                a, b = sorted((i, j))
                if (a, b) not in tree:
                    p = int(C[b, a]) * original[a, b] * phase[i]
                    assert phase.setdefault(j, p) == p
        assert len(phase) > size
    A = sp.diag(*[phase[i] for i in HOMES])
    A = A * C * A
    q = sp.ones(20, 1) * 3
    for (i, j), s in original.items():
        if s != A[j, i]:
            assert (i, j) in tree
            q[i] += 1
            q[j] += 1
    assert q[h] == count
    scaled = [q, A * q]
    for _ in range(7):
        scaled.append(9 * scaled[-2] + 2 * A * scaled[-1])
    return at, {(i, t): F(int(scaled[t][i]), 3**t) for i in HOMES for t in range(1, 9)}
