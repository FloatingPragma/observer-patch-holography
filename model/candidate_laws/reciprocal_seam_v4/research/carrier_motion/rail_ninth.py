"""Ninth field comparison. Fix the interval before opening the new exterior layer."""

import json
from hashlib import sha256

import sympy as sy

from .rail_collar import rail_flux, rail_glue
from .rail_layers import (
    ACTIVE,
    HERE,
    A,
    Cut,
    N,
    X,
    collect,
    decode,
    digest,
    encode,
    last_required,
    positive,
    powers,
    qa,
    qr,
    read,
)


def hank(z, size):
    return sy.Matrix.vstack(*[sy.Matrix.hstack(*z[i : i + size]) for i in range(size)])


def forecast():
    cap = read("rail_caps")
    idx = list(ACTIVE)
    lags = [decode(m)[idx, idx] for m in cap["responses"]]
    lags.append(decode(read("rail_layers")["eighth_direct"])[idx, idx])
    P = decode(cap["static_projection"])
    m = powers(lags) + [sy.zeros(N)]
    lo = last_required(hank(m, 5))
    interval = [(1 + A) * m[i + 1] - m[i + 2] - A * m[i] for i in range(7)]
    hi = -last_required(hank(interval, 4))
    positive(hi - lo)
    u = sy.Poly(sy.chebyshevu(8, X), X)
    fixed = sum((u.nth(i) * m[i] for i in range(8)), sy.zeros(N))
    pred, rad = fixed + 128 * (hi + lo), 128 * (hi - lo)
    c, r = P.T * pred * P, P.T * rad * P
    return (
        c,
        r,
        sha256(
            json.dumps([encode(c), encode(r)], separators=(",", ":")).encode()
        ).hexdigest(),
    )


def diagnose(c, r):
    return {
        "max_bound": str(max(r.diagonal())),
        "signs_forced": sum(
            int(bool(c[i, j] ** 2 > r[i, i] * r[j, j]))
            for i in range(14)
            for j in range(14)
        ),
    }


LOCK = "c00e1964d51c306b02d69bd2de55096999ae8d8578563c7a6de5835ee7fd6174"


def direct(cap):
    c = Cut()
    g = rail_flux.Chart(rail_glue.inputs()[3])
    edges = list(map(tuple, cap["ordered_edges"]))
    for d in edges:
        g.face(*d)
        g.face(*d[::-1])
    sizes = [len(g.area)]
    for _ in range(4):
        for i in range(len(g.area)):
            for a, b in g.boundary[i]:
                g.face(b, a)
        sizes.append(len(g.area))
    assert sizes[:4] == cap["face_counts"]
    _, h, s, ids = qr.apparatus()
    start = qr.sharp(h, s, ids[0], False)
    data = []
    for j, d in enumerate(edges):
        lo, hi = [collect(c, g, start, t, d, 9) for t in (-1, 1)]
        for n in range(1, 8):
            assert [
                (lo[n][0][e] - hi[n][0][e]) / (2 * qa.PHASE) for e in edges
            ] == list(decode(cap["responses"][n])[j, :])
        data.append([(lo[9][0][e] - hi[9][0][e]) / (2 * qa.PHASE) for e in edges])
    return sy.Matrix(data), sizes


def make():
    c, r, k = forecast()
    assert k == LOCK
    cap = read("rail_caps")
    actual, sizes = direct(cap)
    error = actual - c
    ids = list(ACTIVE)
    P = decode(cap["static_projection"])
    assert actual == P.T * actual[ids, ids] * P
    for t in (-1, 1):
        positive((r + t * error)[ids, ids])
    assert all(
        error[i, j] ** 2 <= r[i, i] * r[j, j] and actual[i, j] * c[i, j] > 0
        for i in range(14)
        for j in range(14)
    )
    first = decode(read("rail_layers")["onsite_blocks"][0])
    poly = first.charpoly()
    assert poly.is_sqf
    return {
        "scope": "2a. Prospective ninth paired comparison. Same field stops and phase scale as the seven-lag experiment. Strict interval bounds and a common angular profile control.",
        "source": cap["source"],
        "inputs": {f: digest(HERE / f) for f in ("rail_caps.json", "rail_layers.json")},
        "prediction_digest": k,
        **diagnose(c, r),
        "ninth_direct": encode(actual),
        "face_counts": sizes,
        "largest_absolute_error": str(max(map(abs, error))),
        "first_block_characteristic_polynomial": list(map(str, poly.all_coeffs())),
        "squarefree": bool(poly.is_sqf),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
