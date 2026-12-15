"""Recover the excess exchange action on three pairs from later charge reports."""

import argparse
from itertools import combinations
import json
from pathlib import Path
from scipy.linalg import qr

import numpy as np

from ...dynamics import RATE
from ..rest_reference.eligible import require
from . import tree_orders as o, tree_volume as v, second_volume as second

OUT = Path(__file__).with_suffix(".json")
TOL = 1.0e-5
BUDGET = 0.01
PAIRS = list(combinations(range(6), 2))
WORDS = list(combinations(range(6), 3))
COMPARISONS = ("home", "count", "gram", "word", "selected", "pair", "short")
UNIT = np.eye(3)


def reduced(a):
    base = a[..., 0, 0].real
    return a[..., 1:, 1:] - base[..., None, None] * UNIT


def target(key, f):
    strict, sector, gates, lower, state = second.apparatus(key, f)
    cost = [None] * len(sector.edges)
    for layer, gate in zip(sector.layers, gates, strict=True):
        for j in layer:
            cost[j] = RATE * (state.conj().T @ (state - state[sector.swaps[j]]))
        state = gate @ state
    return reduced(np.array(cost)), strict[0], lower, state, gates


def basis(strict, lower):
    a, b = strict.T
    x, y = lower[:, a], lower[:, b]
    d = x - y
    count = np.column_stack(((x + y) == 0, (x + y) == 2)).astype(float)
    gram = np.stack(
        [d[:, i] * d[:, j] for i, j in zip(*np.triu_indices(3), strict=True)], axis=1
    )
    word = np.prod(lower[:, WORDS], axis=2)
    return lower, count, gram, word, np.prod(lower[:, PAIRS], axis=2)


def effects(state, values):
    return np.einsum("ia,ij,ib->jab", state.conj(), values, state)


def solve(k, F):
    a = F.reshape(-1, 9)
    b = k.ravel()
    op = np.column_stack((a.real, a.imag)).T
    rhs = np.concatenate((b.real, b.imag))
    # Absolute truncation keeps a zero response from calibrating itself on roundoff.
    u, s, w = np.linalg.svd(op, full_matrices=False)
    keep = s > 1.0e-9
    coeff = w[keep].T @ ((u[:, keep].T @ rhs) / s[keep])
    residual = np.linalg.norm(rhs - op @ coeff)
    gain = np.sum(abs(coeff))
    return coeff, float(residual), float(gain)


def experiment(key, f):
    contacts, strict, lower, state, gates = target(key, f)
    k = contacts.sum(axis=0)
    kinds = basis(strict, lower)
    for gate in gates:
        state = gate @ state
    full = effects(state, np.column_stack(kinds))
    readers = list(np.split(full, [6, 12, 18, 38]))

    def choose(bank):
        # Pivot jointly on real and imaginary detector columns, without any prices.
        op = reduced(bank).reshape(-1, 9)
        _, _, perm = qr(np.column_stack((op.real, op.imag)).T, pivoting=True)
        return sorted(perm[:4].tolist())

    pick = choose(readers[3])
    short = choose(readers[4])
    readers.insert(4, readers[3][pick])
    readers.append(readers[5][short])
    out = {}
    for name, reader in zip(COMPARISONS, readers, strict=True):
        coeff, err, gain = solve(k, reduced(reader))
        out[name] = dict(
            weights=coeff,
            baseline=reader[:, 0, 0].real,
            gain=gain,
            residual=err,
            bound=err + TOL * gain,
        )
    # Also price each enrolled contact separately with the same detector.
    edges = {}
    for name, reader in zip(COMPARISONS[3:], readers[3:], strict=True):
        pieces = []
        for price in contacts:
            weights, res, gain = solve(price, reduced(reader))
            pieces.append((weights, res, gain))
        edges[name] = dict(
            weights=np.array([s[0] for s in pieces]),
            residual=max(s[1] for s in pieces),
            gain=max(s[2] for s in pieces),
        )
    out["selected"]["indices"] = np.array(pick)
    out["short"]["indices"] = np.array(short)
    return k, out, edges


def summary():
    _, slots, keys = o.unpack()
    idx = np.array([i for i, key in enumerate(keys) if len(key[1]) == 6])
    wt = np.bincount(slots[slots >= 0])[idx]
    out = {}
    flags = []
    for f in v.FIELDS:
        results = [experiment(keys[i], f) for i in idx]
        expected = v.run([keys[i] for i in idx], f)["extra"]
        k = np.stack([r[0] for r in results])
        require(
            abs(np.diagonal(k, axis1=1, axis2=2) - RATE * expected) < 1.0e-11,
            "exchange calibration",
        )
        require(abs(k.sum(axis=1)) < 1.0e-11, "uniform response")
        require(np.linalg.eigvalsh(k) > -1.0e-11, "positive exchange")
        active = np.linalg.norm(k, axis=(1, 2)) > 1.0e-8
        passed = []
        out[str(f)] = {"active": v.count(active, wt), "zero": v.count(~active, wt)}
        for name in COMPARISONS:
            a = [r[1][name] for r in results]
            bound = np.array([r["bound"] for r in a])
            res = np.array([r["residual"] for r in a])
            gain = np.array([r["gain"] for r in a])
            mask = active & (bound < BUDGET)
            out[str(f)][name] = dict(
                small_residual=v.count(active & (res < 1.0e-8), wt),
                qualified=v.count(mask, wt),
                gain_on_pass=v.interval(gain[mask]),
                largest_bound_on_pass=round(float(bound[mask].max()), 9),
            )
            passed.append(mask)
        for name in COMPARISONS[3:]:
            rows = [r[2][name] for r in results]
            residual = np.array([r["residual"] for r in rows])
            gain = np.array([r["gain"] for r in rows])
            estimated = gain * TOL + residual
            out[str(f)][name]["all_contacts"] = dict(
                qualified=v.count(active & (estimated < BUDGET), wt),
                largest_bound=round(float(estimated.max()), 9),
                worst_gain=round(float(gain.max()), 8),
                residual_over_1e_8=v.count(active & (residual > 1e-8), wt),
            )
        flags.append(passed)
    return dict(
        manifest_sha256=o.ci.g.PIN,
        orders_sha256=o.PIN,
        ordered_patterns=len(idx),
        groups=int(wt.sum()),
        tolerance=TOL,
        budget=BUDGET,
        fields=out,
        both={
            name: v.count(a & b, wt)
            for name, a, b in zip(COMPARISONS, *flags, strict=True)
        },
        absolute_rest_energy=None,
    )


def lookup(group, f):
    key, homes = v.find(group)
    k, out, pieces = experiment(key, f)
    rows = {}
    for name, r in out.items():
        rows[name] = {key: np.round(val, 12).tolist() for key, val in r.items()}
    return dict(
        group=group,
        f=f,
        homes=homes.tolist(),
        neutral_homes=homes[v.panel([key], f)[2][0]].tolist(),
        real=np.round(k.real, 12).tolist(),
        imag=np.round(k.imag, 12).tolist(),
        readers=rows,
        order=[key[0][j] for j in key[2]],
        contacts={
            kind: {a: np.round(b, 12).tolist() for a, b in r.items()}
            for kind, r in pieces.items()
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int)
    parser.add_argument("--field", type=int, choices=v.FIELDS, default=0)
    args = parser.parse_args()
    print(
        json.dumps(
            summary() if args.group is None else lookup(args.group, args.field),
            indent=2,
        )
    )
