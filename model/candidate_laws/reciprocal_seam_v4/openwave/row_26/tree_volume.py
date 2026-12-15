"""One-pass entropy, contrast volume and neutral substitution on sharp v4 trees."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import entr

from ...dynamics import RATE, PHASE_DENOMINATOR
from ..rest_reference.eligible import require
from . import tree_orders as o

OUT = Path(__file__).with_suffix(".json")
FIELDS = (0, -1)


def panel(keys, f):
    """Batch of same-size trees. Orient each flux as in the member count replay."""
    if f not in FIELDS:
        raise ValueError("field")
    edges = np.array([k[0] for k in keys])
    word = np.array([list(k[1]) for k in keys])
    visits = np.array([k[2] for k in keys])
    b, n = word.shape
    m = n // 2
    i = np.arange(b)[:, None]
    a, c = edges.transpose(2, 0, 1)
    x, y = word[i, a], word[i, c]
    require(
        np.isin(np.char.add(x[:, :m], y[:, :m]), ["AD", "DA", "BC", "CB"]),
        "strict labels",
    )
    flux = np.where(np.isin(x, ["B", "D"]) & np.isin(y, ["A", "C"]), -f, f)
    flux[:, :m] = (
        (f + 3 * ((x == "B") | (y == "B"))) * np.where(np.isin(x, ["A", "B"]), 1, -1)
    )[:, :m]
    lower = np.isin(word, ["A", "C"]).astype(float)
    neutral = np.where(lower[i, a[:, :m]] > 0, c[:, :m], a[:, :m])
    return edges[:, :m], lower, neutral, edges[i, visits], flux[i, visits]


def transfer(e, step):
    d = ((e + step) ** 2 - e**2) / (2 * PHASE_DENOMINATOR)
    h = np.hypot(RATE, d)
    return (RATE * np.sin(h) / h) ** 2


def moments(lower, neutral, edges, flux):
    """Single terminal distribution. No intermediate label projection."""
    b, n = lower.shape
    row = np.arange(b)
    m = lower.copy()
    c = m[:, :, None] * m[:, None, :]
    # One vacancy launch per column. Each is a distinct counterfactual.
    v = np.zeros((b, n, n // 2))
    v[row[:, None], neutral, np.arange(n // 2)] = 1
    extra = np.zeros_like(neutral, dtype=float)
    for (a, z), e in zip(edges.transpose(1, 2, 0), flux.T, strict=True):
        ca, cz = c[row, a], c[row, z]
        ma, mz = m[row, a, None], m[row, z, None]
        va, vz = v[row, a], v[row, z]
        require(np.abs(c[row, a, z] - ma[:, 0] * mz[:, 0]) < 5e-13, "unused cut")
        r, s = transfer(e[:, None], 3), transfer(e[:, None], -3)
        # j belongs to at most one of the two independent components.
        triple = ca * mz + cz * ma - m * ma * mz
        move = r * (ca - triple) - s * (cz - triple)
        shift = r * ma * (1 - mz) - s * mz * (1 - ma)
        m[row, a] = (ma - shift)[:, 0]
        m[row, z] = (mz + shift)[:, 0]
        both = c[row, a, z].copy()
        c[row, a] = c[row, :, a] = ca - move
        c[row, z] = c[row, :, z] = cz + move
        c[row, a, z] = c[row, z, a] = both
        c[row, a, a] = m[row, a]
        c[row, z, z] = m[row, z]
        extra += va * (1 - mz) + vz * (1 - ma)
        jump = va * (s * mz + (1 - mz) / 2) - vz * (r * ma + (1 - ma) / 2)
        v[row, a] = va - jump
        v[row, z] = vz + jump
    require(np.abs(v.sum(axis=2) + m - 1) < 5e-13, "sum of vacancies")
    require(np.abs(c.sum(axis=2) - n * m / 2) < 5e-13, "number of lowers")
    return m, c, extra


def meters(strict, m, c):
    """Members report zero, one or two lowers, and signed pair differences."""
    batch, k, _ = strict.shape
    row = np.arange(batch)[:, None]
    x, y = strict.transpose(2, 0, 1)
    both = c[row, x, y]
    one = m[row, x] + m[row, y] - 2 * both
    freq = np.stack([1 - one - both, one, both], axis=2)
    require((freq >= -1e-12) & (freq <= 1 + 1e-12), "probabilities")
    freq = np.where(abs(freq) < 1e-13, 0.0, freq)
    freq = np.where(abs(1 - freq) < 1e-13, 1.0, freq)
    freq = freq.clip(0, 1)
    ent = entr(freq).sum(axis=2)
    require(np.isfinite(ent), "finite entropy")
    diff = c[row, x] - c[row, y]
    g = np.take_along_axis(diff, x[:, None, :], axis=2) - np.take_along_axis(
        diff, y[:, None, :], axis=2
    )
    require(abs(np.diagonal(g, axis1=1, axis2=2) - one) < 1e-12, "diagonal")
    q = np.zeros(batch)
    right = q + 2 / 3
    for _ in range(48):
        mid = (q + right) / 2
        small = entr(1 - mid) + 2 * entr(mid / 2) < ent.mean(axis=1)
        q = np.where(small, mid, q)
        right = np.where(small, right, mid)
    cap = (1 - q) ** (k / 2)
    volume = np.sqrt(np.linalg.det(g))
    require((volume > 0) & (volume <= cap + 1e-12), "entropy volume bound")
    return dict(freq=freq, entropy=ent, gram=g, volume=volume, limit=cap)


def run(keys, f):
    pairs, lower, neutral, edges, flux = panel(keys, f)
    m, c, extra = moments(lower, neutral, edges, flux)
    return dict(**meters(pairs, m, c), extra=extra, upper=neutral)


def table(keys, f):
    for n in range(3, 9):
        index = np.array([i for i, k in enumerate(keys) if len(k[1]) == 2 * n])
        if len(index):
            yield n, index, run([keys[i] for i in index], f)


def count(sel, wt):
    return int(np.asarray(sel).reshape(len(wt), -1).sum(axis=1) @ wt)


def interval(x):
    return [round(float(np.min(x)), 9), round(float(np.max(x)), 9)]


def summary():
    groups, slots, keys = o.unpack()
    weights = np.bincount(slots[slots >= 0])
    out = {}
    for f in FIELDS:
        by_size = {}
        for n, idx, d in table(keys, f):
            wt = weights[idx]
            av = d["entropy"].mean(axis=1)
            active = av > 1e-10
            volume = d["volume"]
            price = d["extra"]
            require(abs(volume[~active] - 1) < 1e-9, "independent control")
            require(
                volume[active] < (1 - 2 * 0.49**2 / n) ** (n / 2), "first active bridge"
            )
            require(
                (price >= -1e-12) & ((abs(price) < 1e-12) | (price > 1e-7)),
                "price separation",
            )
            by_size[n] = dict(
                groups=int(wt.sum()),
                ordered_patterns=len(idx),
                positive_entropy=count(active, wt),
                zero_entropy=count(~active, wt),
                mean_nats_when_positive=interval(av[active]),
                direct_when_positive=interval(volume[active]),
                entropy_bound_when_positive=interval(d["limit"][active]),
                min_gram_eigenvalue=round(
                    float(np.linalg.eigvalsh(d["gram"]).min()), 9
                ),
                deletions=int(n * wt.sum()),
                positive_price=count(price > 1e-7, wt),
                invisible_to_price=count(price <= 1e-7, wt),
                positive_price_in_pi_over_4=interval(price[price > 1e-7]),
                all_slots_resolved=count(np.all(price > 1e-7, axis=1), wt),
                no_slot_resolved=count(np.all(price <= 1e-7, axis=1), wt),
            )
        totals = {
            k: sum(v[k] for v in by_size.values())
            for k in (
                "groups",
                "ordered_patterns",
                "positive_entropy",
                "zero_entropy",
                "deletions",
                "positive_price",
                "invisible_to_price",
                "all_slots_resolved",
                "no_slot_resolved",
            )
        }
        out[str(f)] = dict(
            totals=totals, by_repairs={str(k): v for k, v in by_size.items()}
        )
    return dict(
        manifest_sha256=o.ci.g.PIN,
        catalogue_sha256=o.nc.PINS,
        index_sha256=o.ci.PIN,
        orders_sha256=o.PIN,
        excluded=int((slots < 0).sum()),
        fields=out,
        absolute_rest_mass=None,
    )


def find(group):
    g, slots, keys = o.unpack()
    rows = np.flatnonzero(g["id"] == group)
    if len(rows) != 1:
        raise ValueError("unknown group")
    r = rows.item()
    if slots[r] < 0:
        raise ValueError("open boundary or cycle")
    _, homes, start = o.groups()
    return keys[slots[r]], homes["offset"][
        start[r] : start[r] + 2 * int(g["repairs"][r])
    ].astype(int)


def lookup(group):
    key, addresses = find(group)
    n = len(key[1]) // 2
    fields = {}
    for f in FIELDS:
        d = run([key], f)
        fields[str(f)] = {
            k: np.round(a[0], 10).tolist() for k, a in d.items() if k != "upper"
        }
        fields[str(f)]["neutral_home"] = addresses[d["upper"][0]].tolist()
    return dict(
        group=group,
        homes=addresses.tolist(),
        strict=key[0][:n],
        letters=key[1],
        layers=[
            [key[0][key[2][j]] for j in layer]
            for layer in o._layers([key[0][i] for i in key[2]])
        ],
        first_sweep=fields,
        absolute_rest_mass=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", type=int)
    args = parser.parse_args()
    print(json.dumps(summary() if args.group is None else lookup(args.group), indent=2))
