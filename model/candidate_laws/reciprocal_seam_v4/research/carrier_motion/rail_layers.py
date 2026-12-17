"""Infer a four-layer transfer and predict the eighth paired electric answer from the first seven."""

import json

import sympy as sy

from .rail_caps import ACTIVE, HERE, Cut, collect, decode, digest, encode, qa, qr, read
from .rail_harmonic import inv

N = len(ACTIVE)
A = sy.Rational(1, 3)
X = sy.Symbol("x")


def positive(H):
    """Exact rational elimination. Return the positive pivots."""
    assert H.is_symmetric()
    diag = []
    while H.rows:
        pivot = H[0, 0]
        if pivot <= 0:
            raise ValueError("no strictly positive pivot")
        diag.append(pivot)
        H = H[1:, 1:] - H[1:, 0] * H[0, 1:] / pivot
    return diag


def powers(lags):
    """Invert the triangular second-kind polynomial transform."""
    values = []
    for j, M in enumerate(lags[1:]):
        p = sy.Poly(sy.chebyshevu(j, X), X)
        lower = sum((p.nth(i) * z for i, z in enumerate(values)), sy.zeros(N))
        values.append((M - lower) / 2**j)
    return values


def hankel(z):
    return sy.Matrix.vstack(*[sy.Matrix.hstack(*z[i : i + 4]) for i in range(4)])


def last_required(M):
    B = M[:-N, -N:]
    H = M[:-N, :-N]
    positive(H)
    return B.T * inv(H) * B - M[-N:, -N:]


def chart(G):
    R = sy.eye(G.rows)
    for j in range(N, G.rows, N):
        R[:j, j : j + N] = -inv(G[:j, :j]) * G[:j, j : j + N]
    W = R.T * G * R
    assert W == sy.diag(*(W[i : i + N, i : i + N] for i in range(0, G.rows, N)))
    return R, W


def transfer(R, W, F):
    Z = inv(W) * R.T * F * R
    assert W * Z == Z.T * W
    for i in range(4):
        for j in range(4):
            block = Z[N * i : N * (i + 1), N * j : N * (j + 1)]
            if abs(i - j) > 1:
                assert block.is_zero_matrix
            if i == j + 1:
                assert block == sy.eye(N)
    return Z


def propagate(Z, W, steps):
    b = sy.eye(W.rows)[:, :N]
    prev = sy.zeros(*b.shape)
    v = b
    out = [sy.zeros(N)]
    for _ in range(steps):
        out.append(b.T * W * v)
        prev, v = v, 2 * Z * v - prev
    return out


def infer(lags):
    if len(lags) != 8:
        raise ValueError("seven positive lags required")
    m = powers(lags)
    G = hankel(m)
    F = hankel(m[1:] + [sy.zeros(N)])
    pivots = positive(G)
    lo, hi = last_required(F - A * G), -last_required(G - F)
    positive(hi - lo)
    R, W = chart(G)

    def realize(last):
        return transfer(R, W, F + sy.diag(sy.zeros(3 * N), last))

    low, high = realize(lo), realize(hi)
    assert (low - high)[:-N, :].is_zero_matrix and (low - high)[:, :-N].is_zero_matrix
    Z = (low + high) / 2
    forecast = propagate(Z, W, 8)
    assert forecast[:8] == lags
    assert propagate(high, W, 8)[8] - propagate(low, W, 8)[8] == 128 * (hi - lo)
    return forecast[-1], 64 * (hi - lo), W, Z, pivots


def compare(cap):
    """Direct Q releases on 123 faces. A return to the taps in seven face steps needs three layers."""
    c = Cut()
    p, h, s, ids = qr.apparatus()
    assert cap["source"]["manifest_sha256"] == p.faces["runs"]["level202-r3000"]
    start = qr.sharp(h, s, ids[0], False)
    edges = list(map(tuple, cap["ordered_edges"]))
    data = []
    for d in edges:
        lo, hi = [collect(c, p.chart, start, t, d, 8)[8][0] for t in (-1, 1)]
        data.append([(lo[e] - hi[e]) / (2 * qa.PHASE) for e in edges])
    return sy.Matrix(data)


def make():
    cap = read("rail_caps")
    idx = list(ACTIVE)
    lags = [decode(m)[idx, idx] for m in cap["responses"]]
    S = decode(cap["static_projection"])
    pred, rad, W, Z, pivots = infer(lags)
    # The entire interval is fixed before accessing the direct eighth responses.
    centre, radius = S.T * pred * S, S.T * rad * S
    actual = compare(cap)
    data = actual[idx, idx]
    assert actual == S.T * data * S
    for t in (-1, 1):
        positive(rad + t * (pred - data))
    assert min(map(abs, actual.diagonal())) > 4
    assert all(
        (centre[i, j] - actual[i, j]) ** 2 <= radius[i, i] * radius[j, j]
        for i in range(14)
        for j in range(14)
    )
    return {
        "scope": "2a. Ordered impulses on held material. The finite v4 face bound and symmetry constrain an abstract depth coordinate. No proper radius, gravity or clock conversion.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f) for f in ("rail_caps.json", "rail_radiation.json")
        },
        "layers": 4,
        "width": N,
        "pivots": list(map(str, pivots)),
        "metric_blocks": [encode(W[i : i + N, i : i + N]) for i in range(0, W.rows, N)],
        "onsite_blocks": [encode(Z[i : i + N, i : i + N]) for i in range(0, Z.rows, N)],
        "eighth_centre": encode(centre),
        "eighth_radius_matrix": encode(radius),
        "eighth_direct": encode(actual),
        "sharp_entry_bound": "sqrt(radius[i,i] radius[j,j])",
        "largest_radius": str(max(radius.diagonal())),
        "largest_absolute_error": str(max(map(abs, centre - actual))),
        "signs_forced": sum(
            int(bool(centre[i, j] ** 2 > radius[i, i] * radius[j, j]))
            for i in range(14)
            for j in range(14)
        ),
        "positive_self_returns": sum(int(bool(x > 0)) for x in actual.diagonal()),
        "minimum_self_response": str(min(actual.diagonal())),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
