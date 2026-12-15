"""Test common three-home access to local duration derivatives, including a field check."""

from itertools import product
from pathlib import Path
import argparse
import json

import numpy as np

from . import exchange_meter as e
from . import tree_volume as v, tree_orders as o
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
MIN_GAP = 2 * e.TOL


def solve(bank, targets):
    """A batch of real fits in the Hermitian matrix space with its Frobenius norm."""

    def vector(x):
        a = x.reshape(*x.shape[:-2], 9)
        return np.concatenate((a.real, a.imag), axis=-1)

    b = vector(targets)
    a = vector(e.reduced(bank))
    u, s, h = np.linalg.svd(a, full_matrices=False)
    inv = np.divide(1.0, s, out=np.zeros_like(s), where=s > 1e-9)
    w = ((b @ h.swapaxes(-1, -2)) * inv[:, None, :]) @ u.swapaxes(-1, -2)
    residual = np.linalg.norm(w @ a - b, axis=2)
    return w, residual, e.TOL * np.abs(w).sum(axis=2) + residual, (s > 1e-9).sum(axis=1)


def candidates(key, f):
    k, strict, lower, state, gates = e.target(key, f)
    for gate in gates:
        state = gate @ state
    triples = np.array(list(product(*strict)))
    codes = (lower[:, triples] @ np.array([1, 2, 4])).astype(int)
    bank = e.effects(state, np.eye(8)[codes].reshape(len(lower), 64)).reshape(
        8, 8, 4, 4
    )
    require(abs(bank.sum(axis=1)[:, 1:, 1:] - np.eye(3)) < 1e-11, "normalization")
    prices = np.concatenate([k, k.sum(axis=0, keepdims=True)])
    w, r, b, rank = solve(bank, prices)
    eigen = np.linalg.eigvalsh(bank[:, :, 1:, 1:])
    return dict(
        triples=triples,
        bank=bank,
        w=w,
        r=r,
        b=b,
        rank=rank,
        low=eigen[:, :, 0],
        high=eigen[:, :, -1],
        prices=prices,
    )


def pick(a, b):
    # For each triple and word the two intervals cover arbitrary neutral launches.
    sep = np.maximum(a["low"] - b["high"], b["low"] - a["high"])
    bound = np.maximum(a["b"], b["b"]).max(axis=1)
    valid = sep.max(axis=1) > MIN_GAP
    pool = np.flatnonzero(valid & (bound < e.BUDGET))
    i = int(pool[np.argmin(bound[pool])]) if pool.size else int(np.argmin(bound))
    j = int(np.argmax(sep[i]))
    return i, j, float(sep[i, j]), float(bound[i])


def settings(key):
    return [candidates(key, f) for f in v.FIELDS]


def summary():
    _, slots, keys = o.unpack()
    wt = np.bincount(slots[slots >= 0])
    obs = []
    for s, key in enumerate(keys):
        if len(key[1]) != 6:
            continue
        a, b = settings(key)
        i, j, gap, bound = pick(a, b)
        active = bool(np.linalg.norm(a["prices"]) > 1e-8)
        require(active == (np.linalg.norm(b["prices"]) > 1e-8), "activity")
        obs.append(
            (
                wt[s],
                active,
                gap,
                bound,
                max(a["r"][i].max(), b["r"][i].max()),
                min(a["rank"][i], b["rank"][i]),
            )
        )
    weight, active, gap, bound, res, rank = np.array(obs).T
    live = active > 0
    valid = live & (bound < e.BUDGET)
    both = valid & (gap > MIN_GAP)
    return dict(
        manifest_sha256=o.ci.g.PIN,
        orders_sha256=o.PIN,
        ordered_patterns=len(obs),
        groups=int(weight.sum()),
        active=int(weight[live].sum()),
        matched=int(weight[valid].sum()),
        independent_field_test=int(weight[both].sum()),
        smallest_gap=round(float(gap[both].min()), 10),
        largest_error_bound=round(float(bound[valid].max()), 10),
        residual_above_1e_8=int(weight[valid & (res > 1.0e-8)].sum()),
        common_full_rank=int(weight[valid & (rank == 4)].sum()),
    )


def lookup(group):
    key, homes = v.find(group)
    choices = settings(key)
    i, j, gap, bound = pick(*choices)
    out = {}
    for f, data in zip(v.FIELDS, choices, strict=True):
        out[str(f)] = dict(
            reference=np.round(data["bank"][i, :, 0, 0].real, 12).tolist(),
            field_interval=[
                round(float(data[side][i, j]), 12) for side in ("low", "high")
            ],
            weights=np.round(data["w"][i], 12).tolist(),
            bounds=np.round(data["b"][i], 12).tolist(),
            rank=int(data["rank"][i]),
        )
    use = choices[0]["triples"][i]
    return dict(
        group=group,
        homes=homes.tolist(),
        readers=homes[use].tolist(),
        edges=[key[0][j] for j in key[2]],
        field_word=j,
        field_gap=gap,
        price_bound=bound,
        fields=out,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int)
    args = parser.parse_args()
    print(json.dumps(summary() if args.group is None else lookup(args.group), indent=2))
