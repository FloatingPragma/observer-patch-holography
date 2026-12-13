"""The next service after the signed ten enters the minimum-price fragment space."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import escape as e, spread
from ...research.repair_geometry import colour


def spatial():
    # Pair comparison: d/(d-1) (1-S01) + d (1-S12) >= 1-S02.
    triples = list(permutations(range(3)))
    eye = sp.eye(6)
    a, b, c = [
        eye - eye.extract(colour.action(triples, i, j), range(6))
        for i, j in ((0, 1), (1, 2), (0, 2))
    ]
    polynomials = []
    for d in range(2, 12):
        diff = d * a + d * (d - 1) * b - (d - 1) * c
        coeffs = [int(n) for n in (-diff).charpoly().all_coeffs()]
        assert diff == diff.T and min(coeffs) >= 0
        polynomials.append(coeffs)
    weights = [
        sum(j - i for i, j in combinations(range(12), 2) if i <= k < j)
        for k in range(11)
    ]
    assert max(weights) == 216
    # Check both the six-colour launch and the determinant product exactly.
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    signs = e.m.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    x = np.array(
        [
            [signs.get(w, 0), colour.determinant(w[:3]) * colour.determinant(w[3:])]
            for w in words
        ]
    )
    assert (x * x).sum(0).tolist() == [48, 36]
    np.testing.assert_array_equal(colour.matrix(words) @ x, 18 * x)
    return dict(
        coefficients=polynomials,
        edge_weights=weights,
        odd_sum_lower=str(F(9, max(weights))),
    )


def compression(patterns, k):
    # A C-C edge within a determinant gives its minus sign. Other labels exchange.
    h = np.zeros((16, 16), int)
    for j, w in enumerate(patterns):
        changed = w[:k] + w[k : k + 2][::-1] + w[k + 2 :]
        if changed in patterns:
            h[patterns.index(changed), j] = -1 if w[k : k + 2] == "CC" else 1
    return h


def limits(h):
    return np.linalg.eigvalsh(h)[[0, -1]].tolist()


def next_sweep(x, layers):
    # Start with the already successful amplitudes. Keep them coherent.
    data, spaces, ids = e.m.sector(12)
    _, price, gap, floor = e.setup(data, spaces, ids)
    swaps, det = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    phase = np.exp(-1j * price / 108)[:, None, None]
    v = np.zeros((len(price), 5, x.shape[1]), complex)
    v[floor] = det[None, :, None] * x[:, None, :]
    out = []
    for links in layers:
        v *= phase
        for k in links:
            e.m.gate(k, data, turns)(v)
        z = v[gap].reshape(-1, x.shape[1])
        out.append(limits(z.conj().T @ z))
    return out


def conditional(x, jump, apertures, leading):
    y = np.linalg.qr(x)[0]
    z = np.linalg.qr(x[leading])[0]
    return dict(
        switch=limits(y.conj().T @ jump @ y),
        marked_switch=limits(y.conj().T @ np.diag(np.diag(jump)) @ y),
        terminal_U=limits(y[leading].conj().T @ y[leading]),
        enclosures=[limits(z.conj().T @ (u[leading, None] * z)) for u in apertures],
    )


def read(mounted=False):
    root = Path(e.__file__).parent
    receipts = {
        k: (root / (k + ".json")).read_bytes()
        for k in ("escape", "spread", "branch_readout")
    }
    release, returns, branch = map(json.loads, receipts.values())
    pin = sha256(receipts["escape"]).hexdigest()
    assert pin == returns["escape_sha256"] == branch["input_sha256"]
    assert release["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    route = e.m.route(12, mounted)
    assert all(release[k] == v for k, v in route.items())
    assert route["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    spread.certify(returns["return_trillionths"])
    cap = F(spread.CAPS[0], 1000)
    assert cap == F(185, 1000)
    names = [a + "00" + b for a in branch["patterns"] for b in branch["patterns"]]
    w = np.array([["0CccUL".index(u) for u in word] for word in names])
    q = np.array(e.m.Q)[w]
    assert ((q.cumsum(1) ** 2).sum(1) == 12).all()
    cost = 3 * np.eye(16, dtype=int) - sum(
        compression(names, k) for k in route["layers"][0]
    )
    assert np.array_equal(compression(names, 5), np.eye(16))
    spectrum = sp.Matrix(cost).eigenvals()
    assert spectrum == {2: 3, 3: 4, 4: 7, 5: 2}
    jump = cost * np.pi / 4
    select = w[:, 11] == 4
    assert select.sum() == 8
    fields = np.array(
        [(q * (abs(9 * np.arange(12) - 44) <= 9 * r)).sum(1) / 3 for r in range(1, 7)]
    )
    assert (fields[4, select] == -1 / 3).all() and (fields[5, select] == 0).all()
    x = e.decode(
        next(r for r in release["release"] if r["count"] == 20)["fragment_block"]
    )
    inputs = {
        k: conditional(x[:, s], jump, fields, select)
        for k, s in [("all", slice(None)), ("N", slice(3)), ("P", slice(3, 6))]
    }
    stay = F(163, 325)
    visits = next_sweep(np.linalg.qr(x)[0], route["layers"])
    assert visits[-1][1] <= float(stay * stay)
    return dict(
        manifest=release["manifest"],
        **route,
        hashes={k: sha256(v).hexdigest() for k, v in receipts.items()},
        spatial=spatial(),
        age_lower=float((1 - cap * cap) / 2),
        post_flag_gap_upper=float(stay * stay),
        post_flag_age_lower=float((1 - stay * stay) / 2),
        subsequent_gap_ranges=visits,
        cost_in_exchange_units=cost.tolist(),
        multiplicities=[int(spectrum[i]) for i in range(2, 6)],
        conditioned_on_both=inputs,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
