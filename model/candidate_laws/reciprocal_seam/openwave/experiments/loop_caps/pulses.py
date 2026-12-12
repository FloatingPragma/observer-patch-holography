"""Vacuum quadratures from signed loop returns, using the actual face step."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_26.vacuum_release.sphere import Survey, SEED
from ...row_27.pentagon_light.atlas import neighbours, require, rim
from ...row_27.pentagon_light.local_response.gap import verify as gap
from ....electric import swap_term

HERE = Path(__file__).resolve().parent
LIMB = 10**17
GRID = 10**25
W = 10**31
N = 950


def harmonics(order=N):
    """Laurent coefficients at exp(2i theta), keeping integer numerators."""
    # P_n(z) t^n * 4096^n. Here t z = (1+961*cos(2 theta))/1024.
    a, b = [], [1]
    total = [0] * (order + 1)
    for n in range(order + 1):
        for j, x in enumerate(b):
            total[j] += x << (12 * (order - n))
        if n == order:
            break
        u = b + [0, 0]
        v = a + [0, 0, 0]
        c = []
        for i in range(n + 2):
            y = 4 * u[i] + 1922 * (u[abs(i - 1)] + u[i + 1])
            term, rem = divmod((2 * n + 1) * y - n * 3840**2 * v[i], n + 1)
            require(not rem, "Legendre integrality")
            c.append(term)
        a, b = b, c
    den = 48 << (12 * order)
    return [
        (31 * (1 if i == 0 else 2) * x * W + den // 2) // den
        for i, x in enumerate(total)
    ]


def truncation(w):
    # A positive frequency has 0 <= cos(theta)^2 <= 960/961.
    require((1 - Q(1, 1800)) ** 2 <= Q(960, 961), "Filter range")
    norm = Q(sum(map(abs, w)), W)
    require(norm < 100, "Filter variation")
    # Error of rounding one update on a whole column, in any one face.
    steps = 2 * N
    drift = Q(56 * steps * (steps + 1), 2 * LIMB**2)
    # Difference of two faces, including the constant subtracted at the receiver.
    error = 4 * (Q(31, 48) * 16 * Q(15, 16) ** (N + 1) + Q(N + 1, W)) + 2 * norm * drift
    require(error < Q(1, 10**22), "Mean history resolution")
    return float(error)


def survey():
    s = Survey(4)
    data = (HERE.parents[2] / "runs/manifest.json").read_bytes()
    manifest = json.loads(data)
    item = next(r for r in manifest["runs"] if r["level"] == 4 and r["seed"] == SEED)
    require(manifest["release"] == "20261203-electric-seams-v1", "Release")
    require((len(s.dual), len(s.full.seams)) == (2562, 7680), "Full sphere")
    require(neighbours(s, 0) == [1, 425, 289, 153, 2], "Rotated pole")

    # The spectral certificate is replayed on exactly this graph.
    class Chart:
        F = len(s.dual)
        C = nx.incidence_matrix(
            s.dual, nodelist=sorted(s.dual), oriented=True
        ).T.tocsr()
        area6 = np.array([s.dual.degree[i] for i in range(len(s.dual))])

    cert = gap(Chart)
    return s, dict(
        release=manifest["release"],
        manifest_sha256=sha256(data).hexdigest(),
        archive_sha256=item["archive_sha256"],
        seed=SEED,
        gap=cert,
    )


def circuits(s, f):
    """Full exchanges carry a weak lower around the rim through neutral upper singles."""
    es = rim(s, f)
    flux = np.zeros(len(s.full.seams), dtype=int)
    stocks = {a: 4 for a, _ in es}
    first = es[0][0]
    stocks[first] = 5
    before = stocks.copy()
    for a, b in es:
        j = s.full.index[tuple(sorted((a, b)))]
        move = swap_term(stocks[a], stocks[b])
        stocks[a], stocks[b] = move.left, move.right
        flux[j] = move.flux if a < b else -move.flux
    require(
        stocks == before and all(flux[j] == 3 * u for j, u in s.full.curl[f].items()),
        "Loop",
    )
    return flux


def evolve(adj, cur, prev, k):
    """Rounded q(next) = (4 k q + 2 sum(neighbours))/(3 k) - q(prev).
    Each limb stays far below the signed 64-bit limit. Return (high,low).
    """
    hi, lo = cur
    require(np.abs(hi).max() <= 2 * LIMB, "Growth outside integer envelope")
    y = 4 * k * hi + 2 * (adj @ hi)
    hh = y // (3 * k)
    z = (y - hh * (3 * k)) * LIMB + 4 * k * lo + 2 * (adj @ lo)
    ll = z // (3 * k) - prev[1]
    carry = ll // LIMB
    return hh - prev[0] + carry, ll - carry * LIMB


def returns(s, labels, w):
    """Only differences between faces at distance <= 5 enter the estimator."""
    adj = nx.to_scipy_sparse_array(
        s.dual, nodelist=sorted(s.dual), dtype=np.int64, format="csr"
    )
    k = np.asarray(adj.sum(axis=1)).reshape((-1, 1))
    require(np.all((k == 5) | (k == 6)) and k.sum() == 15360, "Degrees")
    launch = labels[:51]
    initial = np.zeros((len(s.dual), len(launch)), np.int64)
    initial[launch, np.arange(len(launch))] = LIMB
    for j, f in enumerate(launch):
        field = circuits(s, f)
        require(
            np.array_equal(
                field,
                3
                * np.array(
                    [sum(d * (i == f) for i, d in pair) for pair in s.full.sides]
                ),
            ),
            "Impulse",
        )
    cur = prev = initial, np.zeros_like(initial)

    def sample(state):
        v = state[0][labels].astype(object) * LIMB + state[1][labels].astype(object)
        return v - v[:1]

    total = 2 * w[0] * sample(cur)
    for i, c in enumerate(w[1:]):
        for _ in range(2):
            prev, cur = cur, evolve(adj, cur, prev, k)
        total += c * (sample(prev) + sample(cur))
    return total, 2 * W * LIMB**2


def covariance(s):
    dist = nx.single_source_shortest_path_length(s.dual, 0, cutoff=5)
    labels = sorted(dist, key=lambda i: (dist[i], i))
    require(
        [sum(v <= r for v in dist.values()) for r in range(2, 6)] == [16, 31, 51, 76],
        "Rings",
    )
    w = harmonics()
    err = truncation(w)
    h, den = returns(s, labels, w)
    deg = np.array([s.dual.degree[i] for i in labels[:51]], dtype=object)
    gram = (
        nx.laplacian_matrix(s.dual, nodelist=labels, weight=None)
        .toarray()[:51]
        .astype(object)
    )
    require(np.array_equal(gram.diagonal(), deg), "Incomplete one-ring")
    lap = gram @ h
    # Twice the potential and flux covariance, up to the common denominator.
    p = lap
    x = 6 * deg[:, None] * h[:51] - lap
    x = x * 3600 // (deg[:, None] * deg[None, :])
    x = x - x[:1]
    x = x - x[:, :1]

    def sym(a, b):
        return ((a + a.T) * GRID + 2 * b) // (4 * b)

    X = sym(x, 3600 * den)
    P = sym(p, den)
    require(50 * err + 1 / GRID < 1e-21, "Covariance budget")
    return (
        labels[:51],
        X,
        P,
        dict(
            launches=51,
            steps=2 * N,
            weight_norm=float(Q(sum(map(abs, w)), W)),
            transfer_error=err,
            cap_entry_error="1e-21",
            digest=sha256(json.dumps([X.tolist(), P.tolist()]).encode()).hexdigest(),
        ),
    )


if __name__ == "__main__":
    s, meta = survey()
    labels, X, P, rec = covariance(s)
    print(json.dumps([meta, labels, X.tolist(), P.tolist(), rec]))
