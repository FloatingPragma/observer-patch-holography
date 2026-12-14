"""What do proper connected records retain when the third live arm opens?"""

from itertools import permutations
import json
from pathlib import Path
import networkx as nx
import numpy as np
from . import shared_relays as relays

OUT = Path(__file__).with_suffix(".json")
HOLDERS = (291, 290, 481, 483, 480, 482)
EDGES = ((2, 3), (0, 1), (3, 4), (1, 2), (3, 5))
SCALE = 10**13
CAL = OUT.with_name("junction_weights.json")


def chart():
    parent = relays.preparation(4)
    source = relays.source
    row = next(
        x
        for x in json.loads((source.RUNS / "manifest.json").read_bytes())["runs"]
        if x["level"] == 4 and x["seed"] == source.SEED
    )
    with np.load(source.RUNS / row["archive"]) as z:
        rows = z["primary_rows"]
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], rows)
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    r = {(i, j): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row}
    g = nx.Graph(r.keys())
    edges = [(HOLDERS[i], HOLDERS[j]) for i, j in EDGES]
    bridges = set(map(frozenset, nx.bridges(g)))
    assert g.subgraph(HOLDERS).number_of_edges() == 5
    assert all(frozenset(link) in bridges for link in edges)
    order = [r[i, j] for i, j in edges]
    assert order == [1, 21, 2, 24, 3] == [r[j, i] for i, j in edges]
    # Move the colour from the spectator to the new arm.
    m = relays.POTENTIAL[4]
    flow = {(i, j): m.get(i, 0) - m.get(j, 0) for i, j in r}
    path = nx.shortest_path(g, 288, 482)
    for i, j in zip(path[:-1], path[1:], strict=True):
        assert frozenset((i, j)) in bridges
        flow[i, j] -= 1
        flow[j, i] += 1
    negatives = [401, 494]
    assert all(
        sum(flow[i, j] for j in g[i])
        == (1 if i in HOLDERS else -3 if i in negatives else 0)
        for i in g
    )
    return dict(
        level=4,
        release=source.RELEASE,
        seed=source.SEED,
        manifest_sha256=parent["manifest_sha256"],
        archive_sha256=parent["archive_sha256"],
        holders=list(HOLDERS),
        edges=list(map(list, edges)),
        priorities=order,
        negative=negatives,
        field=[flow[e] for e in edges],
    )


def basis(n, edges):
    graph = nx.Graph(edges)
    dist = dict(nx.all_pairs_shortest_path(graph))

    def width(p):
        home = [i for i, j in enumerate(p) if i != j]
        sites = set(home)
        for j in home[1:]:
            sites.update(dist[home[0]][j])
        return len(sites)

    perms = sorted(permutations(range(n)), key=width)
    idx = {p: i for i, p in enumerate(perms)}
    mat = np.array(perms)
    # Tr(P_a^* P_b) counts words fixed by a^{-1} b.
    lookup = np.zeros(n**n, dtype=int)
    coef = n ** np.arange(n)
    for p in mat:
        seen = set()
        count = 1
        for j in range(n):
            if j not in seen:
                count *= 3
                while j not in seen:
                    seen.add(j)
                    j = p[j]
        lookup[p @ coef] = count
    gram = np.array([lookup[(np.argsort(p)[mat] @ coef)] for p in mat])
    # P_p selects input word (output[p[0]],...,output[p[n-1]]).
    actions = []
    for a, b in edges:
        t = np.arange(n)
        t[a], t[b] = b, a
        left = np.array([idx[tuple(t[row])] for row in mat])
        right = np.array([idx[tuple(row[t])] for row in mat])
        actions.append((left, right))
    return mat, np.array(list(map(width, perms))), gram, actions


def pullback(data, actions, imag):
    """Rows store trace coordinates in the complete permutation list."""
    for left, r in reversed(actions):
        data = data + data[:, left[r]] + imag * (data[:, r] - data[:, left])
    return data  # 2**len(actions) times the pulled readings


def reduce_mod(data, p):
    a = np.asarray(data, dtype=np.int64) % p
    piv = []
    for j in range(a.shape[1]):
        k = len(piv)
        pos = np.flatnonzero(a[k:, j])
        if not len(pos):
            continue
        i = k + pos[0]
        a[[i, k]] = a[[k, i]]
        a[k] = a[k] * pow(int(a[k, j]), -1, p) % p
        use = np.flatnonzero(a[:, j])
        use = use[use != k]
        a[use, j:] = (a[use, j:] - a[use, j, None] * a[k, j:]) % p
        piv.append(j)
        if len(piv) == len(a):
            break
    return a[: len(piv)], piv


def proof(p=101, imag=10):
    assert (imag**2 + 1) % p == 0
    mat, size, gram, actions = basis(6, EDGES)
    n = int(sum(size <= 5))
    h = [gram[:n] % p]
    for j in range(4):
        h.append(pullback(h[-1], actions, imag) % p)
    rows = []
    for k in (3, 4, 5):
        count = int(sum(size <= k))
        origin, piv = reduce_mod(h[0][:count], p)
        residual = []
        remaining = [len(piv)]
        for ht in h[1:]:
            y = ht[:count]
            residual.append((y - y[:, piv] @ origin) % p)
            remaining.append(len(piv) - len(reduce_mod(np.hstack(residual).T, p)[1]))
            if remaining[-1] <= (2 if k == 5 else 1):
                break
        rows.append(dict(sites=k, operators=count, remaining_upper=remaining))
    history = len(reduce_mod(np.vstack(h[:4]), p)[1])
    return dict(local=rows, history_lower=history)


def calibrate():
    mat, size, gram, actions = basis(6, EDGES)
    s, V = np.linalg.eigh(gram.astype(float))
    use = s > 1.0e-5
    assert use.sum() == 513
    b = V[:, use] * np.sqrt(s[use])
    dual = b / s[use]
    R = dual.T @ pullback(gram, actions, 1j) @ dual / 32
    L = R - np.eye(len(R))
    assert np.linalg.norm(R.conj().T @ R - np.eye(len(R))) < 1e-9
    cost = (
        sum(
            pullback((gram[[0]] - gram[[left[0]]]) / 2, actions[:k], 1j)[0] / 2**k
            for k, (left, _) in enumerate(actions)
        )
        @ dual
    )
    z, _, rank, gaps = np.linalg.lstsq(L.T, cost, rcond=1e-9)
    mean = cost - z @ L
    bank = np.vstack([b[size <= 5] @ np.linalg.matrix_power(R, t) for t in range(4)])
    x, *_ = np.linalg.lstsq(bank.T, mean, rcond=1e-9)

    def quantize(v):
        return np.rint(np.stack([v.real, v.imag]) * SCALE).astype(np.int64).tolist()

    return dict(
        scale=SCALE, weights=quantize(x.reshape(4, -1)), difference=quantize(z @ dual.T)
    )


def certify(data):
    """Verify the proposed numerical detector using only integer arithmetic."""
    mat, size, gram, actions = basis(6, EDGES)
    n = int(sum(size <= 5))
    x = np.array(data["weights"], dtype=object)
    z = np.array(data["difference"], dtype=object)
    assert data["scale"] == SCALE and x.shape == (2, 4, n) and z.shape == (2, len(mat))
    assert all(type(i) is int for arr in (x, z) for i in arr.flat)
    assert abs(x).sum() < 30 * SCALE

    def rotate(op, subset=actions):
        for left, r in reversed(subset):
            a, b = op[:, r] - op[:, left]
            op = op + op[:, left[r]] + np.stack([-b, a])
        return op

    # X is the four-stop reconstruction, denominator S * 32^3.
    X = np.zeros_like(z)
    for t in range(3, -1, -1):
        if t < 3:
            X = rotate(X)
        X[:, :n] += x[:, t] * 32 ** (3 - t)
    shift = rotate(X) - 32 * X
    err = X + (rotate(z) - 32 * z) * 32**2
    for i, (left, _) in enumerate(actions):
        v = np.zeros_like(z)
        v[0, 0] = 1
        v[0, left[0]] = -1
        err -= rotate(v, actions[:i]) * ((SCALE * 32**3) // 2 ** (i + 1))

    def nsq(v):
        return sum((row @ gram.astype(object)) @ row for row in v)

    return nsq(shift), nsq(err)


def sector_data(word):
    chart_row = chart()
    c = np.argsort(chart_row["priorities"])
    sector = relays.Sector(
        [tuple(chart_row["edges"][i]) for i in c],
        dict(zip(HOLDERS, word, strict=True)),
        [chart_row["field"][i] for i in c],
    )
    assert [[int(c[i]) for i in step] for step in sector.layers] == [
        [0, 1],
        [2, 3],
        [4],
    ]
    assert len(set(sector.fluxes)) == 1
    ids = [sector.owners.index(i) for i in HOLDERS]
    words = np.array([tuple(w[i] for i in ids) for w in sector.words])
    return sector, words


def table(words, perm):
    index = {tuple(w): i for i, w in enumerate(words)}
    return np.array([[index[tuple(w)] for w in words[:, p]] for p in perm])


def operator(words):
    ident = np.eye(len(words), dtype=complex)
    U = ident
    contacts = []
    for i, j in EDGES:
        p = np.arange(6)
        p[i], p[j] = j, i
        flip = ident[table(words, [p])[0]]
        contacts.append(U.conj().T @ (ident - flip) @ U / 2)
        U = (U + 1j * flip @ U) / (1 + 1j)
    return U, np.array(contacts)


def predict():
    from hashlib import sha256

    calibration = json.loads(CAL.read_bytes())
    shift, err = certify(calibration)
    assert shift * 10**22 <= 25 * (SCALE * 32**4) ** 2
    assert err * 10**22 <= 36 * (SCALE * 32**3) ** 2
    weights = np.array(calibration["weights"]) / SCALE
    weights[1] *= -1  # Real part of coefficient times complex comparison.
    mat, size, _, _ = basis(6, EDGES)
    labels = mat[size <= 5]
    samples = {}
    for key in ["211323", "312312", "111222", "221211"]:
        word = tuple(map(int, key))
        sector, words = sector_data(word)
        init = np.flatnonzero((words == word).all(axis=1))[0]
        ids = table(words, labels)
        u, signs = operator(words)
        reads = []
        v = np.eye(len(words), dtype=complex)[init]
        for t in range(7):
            got = sector.evolve(3 * t, np.eye(len(words), dtype=complex)[init])
            assert abs(abs(np.vdot(got, v)) - 1) < 1e-10
            # Each turn contributes a denominator 1+i to the amplitudes.
            # After 5t turns each quadrature lies on the 2**(-5t) grid.
            # Use this exact common-phase-free replay for half-billionth
            # ties, checking every native reading before packing the digest.
            xy = v[ids] @ v.conj()
            assert np.max(abs(got[ids] @ got.conj() - xy)) < 1e-12
            reads.append(np.stack([xy.real, xy.imag]))
            v = u @ v
        # Match probabilities are (1 + the displayed quadrature)/2.
        packed = np.rint(np.stack(reads, axis=1) * 10**9).astype(int)
        estimates = [
            float(np.sum(weights * packed[:, k : k + 4]) / 1e9) for k in range(4)
        ]
        assert np.ptp(estimates) < 1e-7
        samples[key] = dict(
            first_sweep=signs[:, init, init].real.tolist(),
            estimates=[round(a, 7) for a in estimates],
            reading_sha256=sha256(packed.astype("<i8").tobytes()).hexdigest(),
        )
    return dict(
        chart=chart(),
        exact=proof(),
        samples=samples,
        scale=SCALE,
        weights_sha256=sha256(CAL.read_bytes()).hexdigest(),
        shift_squared_numerator=shift,
        error_squared_numerator=err,
    )


if __name__ == "__main__":
    print(json.dumps(predict(), indent=2))
