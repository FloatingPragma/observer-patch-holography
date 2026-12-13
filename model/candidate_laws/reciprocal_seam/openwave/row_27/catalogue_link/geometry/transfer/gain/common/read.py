"""Two paths for the same held charge clock, including a refocused return."""

import argparse
from cmath import exp, phase
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.leak import (
    halo,
)
from .. import read as gain

HERE = Path(__file__).parent
ROUTES = {
    "short": [916, 919, 917, 950],
    "long": [916, 948, 936, 939, 938, 949, 951, 950],
}
NEUTRAL = [
    916,
    919,
    918,
    924,
    913,
    1042,
    1043,
    1040,
    992,
    656,
    659,
    658,
    670,
    665,
    667,
    664,
]
G = s.Rational(1, 108)
MODES = {"one": (1, 0), "two": (1, 1), "echo": (1, -1)}


def chart(collider=None):
    prior, links, d, f, _ = gain.chart(collider)
    gain.stars(links, d, f)
    base = json.loads(halo.PARENT.read_bytes())
    ring = json.loads(halo.HALO.read_bytes())
    if collider:
        assert halo.archive(base, collider) == ring
    tag = sha256(halo.HALO.read_bytes()).hexdigest()
    assert (
        tag
        == json.loads((halo.HERE.parent / "static/readings.json").read_bytes())["halo"]
    )
    edges, D, F, A, _ = gain.support.esc.topology(
        {k: base[k] + ring[k] for k in ("faces", "missing")}
    )
    assert F.shape == (449, 100)
    return prior["manifest_sha256"], prior["rings_sha256"], tag, edges, D, F, A


def prepare(edges, D, F, high, path, kind):
    owners = sorted(set(sum(edges, ())))
    st = dict.fromkeys(owners, 0)
    st.update({916: 5, 924: 5, 664: 4, 968: 4})
    st.update({i: 1 for i, _ in gain.MOVES})
    e = -D.T * s.Matrix([int(i in (916, 924)) for i in owners])
    if high:
        st, _, write = gain.parent.execute(st, edges, gain.MOVES)
        e += write
    assert not any(F.T * e)
    if kind != "forward":
        preload = path if kind == "reverse" else NEUTRAL
        st, _, write = gain.parent.execute(
            st, edges, gain.parent.transposition(preload)
        )
        e += write
    assert D * e == s.Matrix([gain.parent.src.lead.m.t.Q[st[i]] for i in owners])
    word = gain.parent.transposition(path)
    end, tag, w = gain.parent.execute(st, edges, word)
    assert all(tag[x] == {916: 950, 950: 916}.get(x, x) for x in owners)
    assert all(end[x] == st[tag[x]] for x in owners)
    idle = word[: len(path) - 2] + word[len(path) - 1 :]
    idle_stock, idle_tag, zero = gain.parent.execute(st, edges, idle)
    assert (
        idle_stock == st and all(i == j for i, j in idle_tag.items()) and not any(zero)
    )
    q = {"forward": 3, "reverse": -3, "neutral": 0}[kind]
    assert st[916] != st[950]
    assert D * w == s.Matrix([q * ((x == 916) - (x == 950)) for x in owners])
    assert w.dot(w) == q * q * (len(path) - 1)
    return e, w


def blank(F, A):
    T = np.asarray(F, float) / np.sqrt(np.asarray(A.diagonal(), float).ravel())
    k, V = np.linalg.eigh(T.T @ T)
    assert k.min() > 0 and k.max() < 12
    U = T @ V / np.sqrt(k)
    return T, U, V, 9 * np.sqrt(k / (1 - k / 36)), 9 * np.sqrt(k * (1 - k / 36))


def meter(e, w, F, A, cov, changed):
    # On fresh copies change only the magnetic coefficient of face 79.
    b = s.ones(F.cols, 1)
    if changed:
        b[79] = s.Rational(1025, 1024)
    link = F * (A.inv() * (F.T * w)).multiply_elementwise(b)
    k = w.dot(link)
    T, U, V, ve, vm = cov
    y = np.asarray(w, float).ravel()
    m = (y @ T) * np.asarray(b, float).ravel() / 3
    z = y - m @ T.T / 6
    banks = {}
    for name, (i, j) in MODES.items():
        mean = -G * ((i + j) * (w.dot(w) + 2 * w.dot(e)) - 2 * j * link.dot(e) / 9)
        # Scalar commutator for D1 D0 or D1† D0.
        angle = mean + j * k / 972
        variance = (((i * y + j * z) @ U) ** 2) @ ve + ((j * m @ V) ** 2) @ vm
        vis = np.exp(-2 * float(G) ** 2 * variance)
        assert vis > 0.25
        banks[name] = gain.bank(vis * exp(1j * float(angle)))
    return banks


def decode(high, low):
    x, y = [complex(*(2 * m / gain.SCALE - 1 for m in p)) for p in (high, low)]
    if min(abs(x), abs(y)) < 0.25:
        raise ValueError("insufficient return visibility")
    return phase(x / y)


def run(collider=None):
    manifest, rings, halo_hash, edges, D, F, A = chart(collider)
    cov = blank(F, A)
    rows = {}
    for name, path in ROUTES.items():
        cases = {}
        for kind in ("forward", "reverse", "neutral"):
            low, w = prepare(edges, D, F, False, path, kind)
            high, v = prepare(edges, D, F, True, path, kind)
            assert v == w and not any(F.T * (high - low))
            p = s.Matrix(
                [
                    -int(x in (916, 924) or x in dict(gain.MOVES))
                    for x in sorted(set(sum(edges, ())))
                ]
            )
            assert high - low == D.T * p
            l = meter(low, w, F, A, cov, False)
            h = meter(high, w, F, A, cov, False)
            delta = {k: decode(h[k], l[k]) for k in MODES}
            for k, (i, j) in MODES.items():
                assert abs(delta[k] + float(2 * G * p.dot(D * w) * (i + j))) < 2e-8
            cases[kind] = dict(low=l, high=h, contrasts=delta)
            if kind == "forward":
                altered = meter(high, w, F, A, cov, True)
                extra = {k: decode(altered[k], h[k]) for k in MODES}
                planted = (F.T * w)[79] ** 2 / (A[79, 79] * 1024 * 972)
                for k, (_, j) in MODES.items():
                    assert abs(extra[k] - float(j * planted)) < 2e-8
                cases[kind].update(high_face79=altered, extra=extra)
        rows[name] = dict(path=path, cases=cases)
    return dict(
        manifest_sha256=manifest,
        geometry=rings,
        halo=halo_hash,
        neutral_preload=NEUTRAL,
        denominator=gain.SCALE,
        order="X then Y",
        routes=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print(
            "Verified matched routes, both charge signs, neutral and refocused controls."
        )
    else:
        print(json.dumps(result, indent=2))
