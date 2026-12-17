"""Which charge and exchange scores can be constant under free v5 sweeps?"""

import json

import numpy as np

from . import uniform as u

LAYERS = u.split_cost.LAYERS
OFFSETS = (28, 56)
RANK_UNIT = 10**10
RATE_ERROR = 1e-10


def channels(cuts, k):
    """Represent the layout and odd columns after dropping exact transfers."""
    if not k:
        return np.arange(1, len(cuts)), list(range(8))
    active = LAYERS[k - 1]
    fixed = np.delete(cuts, active, axis=1)
    _, first = np.unique(fixed, axis=0, return_index=True)
    return np.setdiff1d(np.arange(len(cuts)), first), [
        j for j in range(8) if j not in active
    ]


def rank_bound(m):
    a, s, b = np.linalg.svd(m, full_matrices=False)
    left = (b.T / s) @ a.T
    assert np.linalg.norm(left @ m - np.eye(m.shape[1])) < 1e-5
    # Frobenius residual and inverse bound, then allow two rate errors.
    floor = (1 - 1e-4) / (1.0001 * np.linalg.norm(left))
    floor -= 2 * RATE_ERROR * np.sqrt(m.size)
    assert floor > 0
    return {
        "shape": list(m.shape),
        "minimum_singular": round(float(s[-1] * RANK_UNIT)),
        "lower_bound": int(floor * RANK_UNIT),
    }


def frame(x, odd):
    """One column for each launch, rows for complete terminal outcomes."""
    p = (abs(x.reshape(252, 5, -1)) ** 2).sum(1)
    rates = np.array([(x.conj() * (o @ x)).sum(0).real for o in odd])
    assert max(abs(p.sum(0) - 1)) < 1e-11
    return p, rates


def trial(g, companion, radii):
    keep = g.data[0][:, 9] == companion
    select = np.repeat(keep, 5)
    cuts = g.data[3][keep, :9]
    assert np.all(cuts[:, 8] == (0 if companion == 4 else 3))
    assert len(np.unique(cuts, axis=0)) == 252
    q = np.diff(cuts, axis=1, prepend=0)
    odd = [(g.eye - s)[select][:, select] / 2 for s, _ in g.gates[:8]]
    stages = [
        (g.layer(a)[select][:, select], g.generator(a)[select][:, select])
        for a in LAYERS
    ]
    x = u.split_cost.split(g, companion)[select].toarray().astype(complex)
    columns = [channels(cuts, k) for k in range(5)]
    assert [len(c) for c, _ in columns] == [251, 123, 162, 123, 70]
    all_frames, prices, held = [], [], {}
    for t in range(max(OFFSETS) + 4):
        k = t % 4
        if t <= 20 or (t - k) in OFFSETS:
            p, odd_rates = frame(x, odd)
        if t <= 20:
            all_frames.append((p, odd_rates))
        gate, h = stages[k]
        if t in OFFSETS:
            sites = p.mean(1) @ q / 3
            held[str(t)] = {
                "shells": u.record(np.bincount(radii, weights=sites)),
            }
        if t < 20 or (t - k) in OFFSETS:
            rates = ((cuts**2).sum(1) / 108) @ p
            rates += np.pi / 2 * odd_rates[list(LAYERS[k])].sum(0)
            assert max(abs(rates - (x.conj() * (h @ x)).sum(0).real)) < 1e-11
            if k == 0:
                total = np.zeros(252)
            total += rates
            if k == 3:
                if t < 20:
                    prices.append(total)
                else:
                    held[str(t - k)]["price"] = u.record(total.mean())
        x = gate @ x

    def rows(base):
        parts = []
        for k, (ix, edges) in enumerate(columns):
            p, odds = all_frames[base + k]
            parts.extend([p[ix].T, odds[edges].T])
            if k:
                last, previous = all_frames[base + k - 1]
                for j in LAYERS[k - 1]:
                    d = cuts[:, j] ** 2 / 108
                    bal = d @ (p - last) + (np.pi / 2) * (odds[j] - previous[j])
                    assert max(abs(bal)) < 1e-11
        return np.column_stack(parts)

    differences = np.diff([rows(4 * n) for n in range(5)], axis=0)
    short = np.vstack(differences[:3])[:, :684]
    full = np.vstack(differences)
    prices = np.array(prices)
    first = abs(prices[1] - prices[0]).argmax()
    return {
        "four_offsets": rank_bound(short),
        "with_closure": rank_bound(full),
        "mean_prices": u.record(prices.mean(1)),
        "mixed": u.record(sum(h.diagonal().mean().real for _, h in stages)),
        "held": held,
        "witness": {
            "charges_in_thirds": q[first].tolist(),
            "first_two": u.record(prices[:2, first]),
        },
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, LAYERS))))
    r = u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    u.embedding(g)
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "unit": u.UNIT,
        "rank_unit": RANK_UNIT,
        "N": trial(g, 4, r),
        "P": trial(g, 5, r),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
