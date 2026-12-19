"""Read the two outside answers without requiring future holds or another write."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ..reunion_stock import read as source

HERE = Path(__file__).parent
CUT = float(np.log(200 * 64 / 0.01))


def footprints(mesh):
    """Five contacts used and the prior contacts supplying the four outside loads."""
    past = [0] * mesh.n
    incoming = [[0] * 3 for _ in past]
    at = [[0] * 3 for _ in past]
    for layer in mesh.visits:
        for e in layer:
            a, b = mesh.pair[e]
            i, j = mesh.slot[e]
            incoming[a][i], incoming[b][j] = past[b], past[a]
            bit = 1 << int(e)
            at[a][i] = at[b][j] = bit
            past[a] = past[b] = past[a] | past[b] | bit
    for e in np.flatnonzero((mesh.slot == 0).all(1)):
        a, b = mesh.pair[e]
        own = 0
        inputs = 0
        for h in (a, b):
            for k in range(3):
                own |= at[h][k]
                inputs |= incoming[h][k]
        assert own.bit_count() == 5
        if not own & inputs:
            yield int(e), own, inputs


def select(mesh, odd):
    """Each write has a fresh set of eligible odd totals at its opening."""
    candidates = list(footprints(mesh))
    rows = []
    for t, mask in enumerate(odd):
        taken = 0
        reserved = 0
        for e, own, inputs in candidates:
            if mask[e] and not (own & (taken | reserved) or inputs & taken):
                rows.append((t, e))
                taken |= own
                reserved |= inputs
    return np.array(rows, int).reshape(-1, 2).T


def measure(info, tape):
    mesh = source.reader.layout(info)
    log = source.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    book = source.words(info, mesh)
    opening = log[:, :, 0].T // 27
    odd = opening[:, mesh.pair].sum(2) % 2 == 1
    t, e = select(mesh, odd)
    h = mesh.pair[e]
    a, b, r, s = book[t, e].T
    q = a + b - 2
    X = (r != 1).astype(int)
    np.testing.assert_array_equal(X, q * (tape["lo"][t, e] - tape["hi"][t, e]) > 0)
    np.testing.assert_array_equal(s, 1 + q * (1 - X))
    # Each central report records both ends. Check the outside home's copy too.
    idx = np.empty((mesh.n, 3), int)
    idx[mesh.pair, mesh.slot] = np.arange(len(mesh.pair))[:, None]

    def outside(k):
        edge = idx[h, k]
        side = (mesh.pair[edge, 0] == h).astype(int)
        partner = mesh.pair[edge, side]
        code = log[partner, t[:, None], mesh.slot[edge, side]]
        other = log[h, t[:, None], k]
        np.testing.assert_array_equal(code // 27, other // 9 % 3)
        np.testing.assert_array_equal(code // 3 % 3, other % 3)
        return code // 27, code // 3 % 3

    c, _ = outside(1)
    d, Y = outside(2)
    return dict(t=t, e=e, q=q, X=X, c=c, d=d, Y=Y)


def kernel(k, y):
    """Probability of y from stochastic rounding of k/4."""
    return np.maximum(0, 4 - np.abs(4 * y - k)) / 4


def likelihood(q, c, d, y):
    rows = []
    for x in (0, 1):
        k = 1 + q[:, None] * [x, 1 - x] + c + 2 * d
        rows.append(kernel(k, y).prod(1))
    return np.stack(rows, axis=1)


def log_gain(prob, x):
    denom = prob.mean(1)
    ratio = np.divide(
        prob[np.arange(len(x)), x], denom, out=np.ones_like(denom), where=denom > 0
    )
    return np.log(0.1 + 0.9 * ratio)


def score(data):
    X, q, c, d, y = [data[k] for k in ("X", "q", "c", "d", "Y")]
    probs = likelihood(q, c, d, y)
    if np.any(probs[np.arange(len(X)), X] <= 0):
        raise ValueError("record outside the conditional support")
    gain = log_gain(probs, X)
    reverse = log_gain(probs, 1 - X)
    blank = log_gain(likelihood(q, c, d, d), X)

    def contrast(v):
        return q * (v[:, 0] - v[:, 1])

    z4 = contrast(4 * y - c - 2 * d)
    g = contrast(c + d)
    eligible = np.all((q[:, None] * (c - 1) >= 0) & (q[:, None] * (d - 1) >= 0), axis=1)

    def hist(z):
        assert np.all(abs(z) <= 14)
        return np.bincount(z + 14, minlength=29).tolist()

    def group(mask, tilt):
        row = dict(
            n=int(mask.sum()),
            arrive=float(gain[mask].sum()),
            reverse=float(reverse[mask].sum()),
            blank=float(blank[mask].sum()),
            signal=hist((z4 * (2 * X - 1))[mask]),
        )
        if tilt:
            p = 1 / (1 + 4.0 ** (-g[mask]))
            a, b = probs[mask].T
            row["bias"] = hist((z4[mask] * np.sign(g[mask])))
            row["fair"] = float(np.log((a + b) / 2 / ((1 - p) * a + p * b)).sum())
            row["opposite"] = float(np.log((a + b) / 2 / (p * a + (1 - p) * b)).sum())
        return row

    return dict(
        all=group(np.ones(len(q), bool), False),
        equal=group(eligible & (g == 0), False),
        one=group(eligible & (abs(g) == 1), True),
        two=group(eligible & (abs(g) == 2), True),
        unequal=group(eligible & (g != 0), True),
    )


def one(job):
    pin, info, tape = source.extract(job)
    data = measure(info, tape)
    return (
        job[1],
        pin,
        dict(
            writes=info["passes"],
            last=int(np.sum(data["t"] == info["passes"] - 1)),
            groups=score(data),
        ),
    )


def run(data, extra, large):
    prior = json.loads((source.HERE / "read.json").read_bytes())["cases"]
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, row in pool.map(one, source.jobs(data, extra, large)):
            if key in cases:
                raise ValueError("duplicate history")
            cases[key] = row
            if pin is not None:
                pins[key] = pin, None
            print(key, row["groups"]["all"]["n"], flush=True)
    source.replication.combine(pins, lambda z: len(z))
    if cases.keys() != prior.keys() or len(cases) != 180:
        raise ValueError("missing history")
    panels = {
        level: source.total([r for k, r in cases.items() if k.startswith(level)])
        for level in ("L2", "L3")
    }
    return dict(cut=CUT, panels=panels, cases=cases)


def save(report):
    text = json.dumps(report, allow_nan=False)
    (HERE / "read.json").write_text(text.replace('}, "L', '},\n"L') + "\n")


if __name__ == "__main__":
    save(run(**vars(source.parser().parse_args())))
