"""An independent determinant proof and local timing audit for the 15-home tree."""

import json
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from flint import acb, acb_poly, arb, ctx

from ..ranks import rank, realify

HERE = Path(__file__).resolve().parent
COMMON = HERE.parents[1]
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
HIST = "2c914ce682555d5fd262c7905fa2f00ccb1dfa4e38ac53160df5ad273b844fd0"
CHOICES = "a43a131a5060d47b948e626a4ae6365ae4b71c12dfc6c4a7d664aba67a7e264f"
Q = 10**15
SEED = 20261217928
WINDOW = 1024


def read(path, digest=None):
    data = path.read_bytes()
    if digest is not None:
        assert sha256(data).hexdigest() == digest
    return json.loads(data)


def load():
    assert __debug__
    catalog = read(COMMON / "stationarity/ceiling.json", HIST)
    run = HERE.parents[4] / "cloud/receipts/level202-r13952"
    m = read(run / "manifest.json", PIN)
    sha = m["files"]["level202-r13952/catalogue/central.json"]["sha256"]
    source = read(run / "catalogue/central.json", sha)
    assert sha == catalog["catalogue"] and catalog["manifest"] == PIN
    homes = catalog["sites"]
    keys = sorted(
        [r["depth"], *[v - 1597150000 for v in r["owners"]]]
        for r in source
        if r["depth"] and all(v - 1597150000 in homes for v in r["owners"])
    )
    assert keys == catalog["order"]
    fields = [k for k, n in catalog["words"]]
    assert len(fields) == 432 and all(x[0] == x[6] == 0 for x in fields)
    edges = [(k, a, b) for k, (_, a, b) in enumerate(keys) if k not in (0, 6)]
    counts = read(COMMON / "consensus/counts.json", CHOICES)
    rates = read(COMMON / "consensus/rates.json", counts["rates_sha256"])
    return homes, edges, fields, counts, rates


def period(edges):
    h = {}
    for _, a, b in edges:
        h[a] = h[b] = 1 + max(h.get(a, 0), h.get(b, 0))
    return max(h.values())


def outward(edges, sender):
    q = [sender]
    follow = []
    for i in q:
        for k, a, b in edges:
            if a == i and b not in q:
                follow.append((i, b, k, 1))
                q.append(b)
            if b == i and a not in q:
                follow.append((i, a, k, -1))
                q.append(a)
    assert len(follow) == len(edges) == len(q) - 1
    return follow


@cache
def stay(delta):
    # Divide out the electric phase of the occupied parent for one layer.
    d = arb(delta) / 216
    g = arb.pi() / 4
    w = (g * g + d * d).sqrt()
    return acb(0, -g - d).exp() * acb(w.cos(), d * w.sin() / w)


@cache
def phase(cost, layers):
    return acb(0, -arb(cost) * layers / 108).exp()


def generating(branch, sender, profile, layers, charge=4):
    """Return numerator and denominator of the leaf or interior diagonal resolvent."""
    cost = {sender: 0}
    for a, b, k, s in branch:
        cost[b] = cost[a] + charge * (charge + 2 * s * profile[k])
    zero = {i: acb_poly([1]) for i in cost}
    one = {i: acb_poly([0, -phase(v, layers)]) for i, v in cost.items()}
    for a, b, _, _ in reversed(branch):
        diff = cost[b] - cost[a]
        zero[a] *= zero[b] + one[b] * stay(-diff)
        one[a] *= zero[b] * stay(diff) + one[b] * acb(0, -1)
    return zero[sender], zero[sender] + one[sender]


def probabilities(num, den, stop):
    assert den[0] == 1
    a = [acb(1)]
    for n in range(1, stop + 1):
        a.append(num[n] - sum(den[j] * a[n - j] for j in range(1, n + 1)))
    return [abs(z) ** 2 for z in a]


def local_colour(edges, sender, n):
    """Integer numerators of occupation probabilities, rounded down by less than 1/Q."""
    v = {k: (int(k == sender), 0, 0) for _, x, y in edges for k in (x, y)}
    out = []
    for _, a, b in edges * n:
        x, y, r = v[a]
        u, w, s = v[b]
        t = max(r, s)
        x, y = x << (t - r), y << (t - r)
        u, w = u << (t - s), w << (t - s)
        v[a] = (x + y + u - w, y - x + u + w, t + 1)
        v[b] = (x - y + u + w, x + y - u + w, t + 1)
        if sender in (a, b):
            i, j, k = v[sender]
            out.append(((i * i + j * j) * Q) >> (2 * k))
    return out


def decode(values, table, n):
    y = np.asarray(values, dtype=np.float64) / n
    t = np.asarray(table, dtype=np.float64) / Q
    idx = np.argsort(t)
    t = t[idx]
    radius = sqrt(13 / n) + 1e-11 + 2e-15
    a = np.searchsorted(t, y - radius)
    b = np.searchsorted(t, y + radius, side="right")
    assert np.all(b == a + 1)
    return idx[a]


def exact_colour(homes, edges):
    # Each 30 by 30 integer matrix represents 2^14 times one complex return.
    I = realify([[int(i == j) for i in homes] for j in homes])
    U = I
    for _, a, b in edges:
        i, j = homes.index(a), homes.index(b)
        D = [[2 * int(x == y) for x in homes] for y in homes]
        D[i][i] = D[j][j] = 1 - 1j
        D[i][j] = D[j][i] = 1 + 1j
        U = realify(D) * U
    powers = [I]
    for _ in range(14):
        powers.append(powers[-1] * U)
    tr = [Fraction(sum(int(U[i + k, i]) for i in range(15)), 2**14) for k in (0, 15)]
    ranks = [
        rank([[int(M[j, i]) for j in range(30)] for M in powers]) for i in range(15)
    ]
    assert min(ranks) == 15 and sum(x * x for x in tr).denominator > 1
    return {"trace": list(map(str, tr)), "min_cyclic_rank": min(ranks)}


def report():
    homes, edges, fields, counts, rates = load()
    rng = np.random.default_rng(SEED)
    L = period(edges)
    assert L == 5
    answer = {
        "manifest": PIN,
        "profiles_sha256": HIST,
        "counts_sha256": CHOICES,
        "seed": SEED,
        "window": WINDOW,
        "layers": L,
        "n": counts["n"],
        "homes": {},
        "colour": exact_colour(homes, edges),
    }
    with ctx.workprec(160):
        for home in homes:
            key = str(home)
            obs = counts["senders"][key]
            raw = local_colour(edges, home, WINDOW)
            degree = len(raw) // WINDOW
            controls = obs["colour_control"]
            (near,) = [
                i for i, level in enumerate(raw) if abs(level / Q - controls[0]) < 1e-11
            ]
            # The stored colour control is a computed mean, with no sampling error.
            p = raw[near] / Q
            assert all(abs(p - c) < 1e-11 for c in controls)
            n = counts["n"]
            shots = rng.binomial(n, controls[0], len(fields)).tolist()
            dates = decode(shots, raw, n)
            assert np.all(dates == near) and (near + 1) % degree == 0
            stop = (near + 1) // degree
            branch = outward(edges, home)
            verified = []
            for x in fields:
                prob = probabilities(*generating(branch, home, x, L), stop)[-1]
                nearest = round(float(prob) * Q)
                assert abs(prob * Q - nearest) < 1
                verified.append(nearest)
            ids = decode(obs["counts"], verified, n)
            assert stop == 13
            assert (
                max(abs(x - y) for x, y in zip(verified, rates[key], strict=True)) <= 1
            )
            assert ids.tolist() == list(range(len(fields)))
            gap = min(abs(x - raw[near]) for i, x in enumerate(raw) if i != near)
            answer["homes"][key] = {
                "local_contact": int(near + 1),
                "return": int(stop),
                "nearest_colour_gap_floor_e15": int(gap - 1),
                "colour_trials": len(shots),
                "colour_totals_sha256": sha256(json.dumps(shots).encode()).hexdigest(),
                "charges_verified": len(ids),
            }
    return answer


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(report(), indent=2) + "\n")
