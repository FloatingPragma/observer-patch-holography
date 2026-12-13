"""Read two one-interval phase gains on the stationary 916/924 transfer."""

import argparse
from cmath import exp, phase
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from .. import read as parent
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support import (
    read as support,
    rings,
)

HERE = Path(__file__).resolve().parent
SITES = ((916, 1048), (924, 918))
MOVES = [(919, 917), (948, 936), (1048, 1051), (913, 1042), (918, 1049), (927, 926)]
CYCLE = [1048, 1051, 1049, 1054, 1042, 913, 924, 918, 919, 916]
GAMMA = Q(1, 108)
CHANGED = Q(1025, 1024)
SCALE = 10**9


def chart(collider=None):
    data = Path(support.__file__).parent
    prior = json.loads((data / "readings.json").read_text())
    raw = (data / "rings.json").read_bytes()
    assert sha256(raw).hexdigest() == prior["rings_sha256"]
    static = json.loads((data / "static/readings.json").read_text())
    assert static["geometry"] == prior["rings_sha256"]
    assert static["manifest_sha256"] == prior["manifest_sha256"]
    assert static["main"] == [916, 924] and static["upper"] == [664, 968]
    pair = next(b for b in static["choices"] if b["centres"] == static["main"])
    assert pair["swaps"] == [list(e) for e in MOVES]
    assert (pair["low"], pair["high"], pair["work"]) == ("1/6", "1/3", "1/6")
    geometry = json.loads(raw)
    if collider:
        assert geometry == rings.archive(collider)
    edges, D, C, A, _ = support.esc.topology(geometry)
    assert C.shape == (284, 61) and D.rows == 224
    return prior, edges, D, C, A


def stars(edges, D, C):
    owners = sorted(set(sum(edges, ())))
    stocks = {x: 0 for x in owners}
    stocks.update({916: 5, 924: 5, 664: 4, 968: 4})
    stocks.update({i: 1 for i, _ in MOVES})
    field = -D.T * Matrix([int(x in (916, 924)) for x in owners])
    after, _, work = parent.execute(stocks, edges, MOVES)
    assert work == -D.T * Matrix(
        [int(x in (916, 924) or x in dict(MOVES)) for x in owners]
    )
    assert not field.dot(work)
    pulse = C[:, 27] + C[:, 58]
    assert pulse.dot(pulse) == 10
    out = []
    for st, g, cost in [(stocks, field, 6), (after, field + work, 12)]:
        assert D * g == Matrix([parent.src.lead.m.t.Q[st[x]] for x in owners])
        assert not any(C.T * g) and g.dot(g) == cost
        assert all((g + s * pulse).dot(g + s * pulse) - cost == 10 for s in (1, -1))
        word = parent.transposition(CYCLE[:2]) + parent.transposition(
            CYCLE[1:] + CYCLE[:1]
        )
        assert len(word) == 18
        if parent.execute(st, edges, word)[2] == -pulse:
            word.reverse()
        for sign in (1, -1):
            final, tag, w = parent.execute(st, edges, word[::sign])
            assert final == st and all(i == j for i, j in tag.items())
            assert w == sign * pulse
        values = []
        for a, b in SITES:
            k = edges.index(tuple(sorted((a, b))))
            q = parent.src.lead.m.t.swap_term(st[a], st[b]).flux
            assert (
                pulse[k] == (1 if a < b else -1)
                and g[k] * pulse[k] == -1
                and q in (3, 4)
            )
            values.append([int(g[k] * pulse[k]), int(q)])
        out.append(
            dict(
                field_price=str(Q(cost, 36)),
                initial_E_and_q=values,
                positive_word=[list(e) for e in word],
            )
        )
    return out


def covariance(edges, C, A):
    # Numerical c5 control on just the 61 retained faces.
    B = np.array(C, float) / np.sqrt(np.array(A.diagonal(), float).ravel())
    k, U = np.linalg.eigh(B.T @ B)
    assert 0 < k.min() and k.max() < 12
    row = B[[edges.index(tuple(sorted(pair))) for pair in SITES]] @ U
    row[1] *= -1
    return 9 * (row / np.sqrt(k * (1 - k / 36))) @ row.T


def phasor(field, q, write, gain, var, offset=0):
    delta = q * q + 2 * q * (field + write)
    return exp(1j * (offset - float(gain) * delta) - 2 * float(gain * q) ** 2 * var)


def bank(z):
    return [round(SCALE * (1 + x) / 2) for x in (z.real, z.imag)]


def decode(q, pos, neg):
    def z(b):
        return complex(*(2 * x / SCALE - 1 for x in b))

    a, b = z(pos), z(neg)
    if min(abs(a), abs(b)) < 0.8:
        raise ValueError("insufficient visibility for this calibration")
    return -phase(a / b) / (4 * q)


def run(collider=None):
    data, edges, D, C, A = chart(collider)
    cov = covariance(edges, C, A)
    layouts = stars(edges, D, C)
    results = []
    for i, layout in enumerate(layouts):
        for change in (False, True) if i else (False,):
            gains = [GAMMA, GAMMA * (CHANGED if change else 1)]
            x = layout["initial_E_and_q"]
            pairs = [
                [bank(phasor(f, q, w, g, v)) for w in (1, -1)]
                for (f, q), g, v in zip(x, gains, cov.diagonal(), strict=True)
            ]
            measured = [decode(q, *p) for (_, q), p in zip(x, pairs, strict=True)]
            assert all(
                abs(y - float(g)) < 3e-10 for y, g in zip(measured, gains, strict=True)
            )
            results.append(
                dict(
                    placement=i,
                    injected_right_change=change,
                    banks=pairs,
                    read_gains=[round(y, 12) for y in measured],
                    right_over_left=round(measured[1] / measured[0], 9),
                )
            )
    return {
        **{
            k: data[k]
            for k in (
                "release",
                "run",
                "manifest_sha256",
                "lead",
                "blocks",
                "rings_sha256",
            )
        },
        "contacts": [list(pair) for pair in SITES],
        "preparation": [list(x) for x in MOVES],
        "placements": layouts,
        "fixture_covariance": cov.round(9).tolist(),
        "positive_fraction_denominator": SCALE,
        "order": "station, positive then negative circulation, X then Y",
        "results": results,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = run(args.collider)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified both star placements and the right-only change.")
    else:
        print(json.dumps(data, indent=2))
