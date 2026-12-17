"""Full cross-check using the v5 Sector basis after a recorded all-single primary."""

import json
from hashlib import sha256
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ..boundary.source import law
from .response import HERE, J, load, tree

SEED = 202612170927
N = 2**50
T = 26
PAD = 1e-11


def native(reg, edges, keys, sender, field, j):
    sites = reg["sites"]
    s = sites.index(sender)
    word = [1] * 15
    tag = 5 if j == 4 else 2
    word[s] = tag
    assert law.Q[1] - law.Q[tag] == j
    flux = [field[k] for k in keys]
    [((after, links, records), amp)] = law.primary(word, edges, flux).items()
    assert after == tuple(word) and links == tuple(flux) and amp == 1
    assert len(records) == 14
    z = law.Sector(edges, dict(enumerate(after)), links)
    assert len(z.words) == 15 and z.words[0][s] == tag
    local = [i for i, layer in enumerate(z.layers) if any(s in edges[k] for k in layer)]
    gates = [expm(-1j * z._generator(layer)) for layer in z.layers]
    x = np.zeros(15, dtype=complex)
    x[0] = 1
    for t in range(13):
        for i, gate in enumerate(gates):
            x = gate @ x
            if t == 12 and i == local[-1]:
                return float(abs(x[0]) ** 2), 13 * len(local)
    raise ValueError("no local detector")


def decode(n, hits, rates):
    radius = sqrt(T / (2 * n)) + PAD
    return [
        k for k, rate in enumerate(rates) if abs(hits / n - rate / 10**15) <= radius
    ]


def run():
    reg, fields, matched = load()
    design = tree(reg)
    keys = design["trees"][0]
    edges = [tuple(map(reg["sites"].index, reg["order"][k][1:])) for k in keys]
    cert = json.loads((HERE / "certificate.json").read_text())
    path = HERE / "rates.json"
    rates = json.loads(path.read_text())
    rng = np.random.default_rng(SEED)
    out = {
        "seed": SEED,
        "n": N,
        "radius": sqrt(T / (2 * N)) + PAD,
        "rates_sha256": sha256(path.read_bytes()).hexdigest(),
        "senders": {},
    }
    for s in reg["sites"]:
        key = str(s)
        column = rates[key]
        a = cert["senders"][key]
        gap = a["thirteen"]["lower_e15"] / 10**15
        assert gap > 2 * out["radius"] + 1e-14
        maxerr = 0
        counts = [0] * len(fields)
        for idx in rng.permutation(len(fields)).tolist():
            p, visits = native(reg, edges, keys, s, fields[idx], J)
            assert visits == a["local_visits"]
            maxerr = max(maxerr, abs(p - column[idx] / 10**15))
            hits = int(rng.binomial(N, p))
            assert decode(N, hits, column) == [idx]
            counts[idx] = hits
        assert maxerr < PAD
        controls = [
            native(reg, edges, keys, s, f, 0)[0]
            for f in (fields[0], fields[matched], fields[-1])
        ]
        assert max(controls) - min(controls) < PAD
        out["senders"][key] = {
            "maximum_error": maxerr,
            "counts": counts,
            "colour_control": controls,
            "nearest_to_archive_e15": min(
                abs(column[matched] - x) for i, x in enumerate(column) if i != matched
            ),
        }
    return out


if __name__ == "__main__":
    out = run()
    (HERE / "counts.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(
        len(out["senders"]),
        sum(len(x["counts"]) for x in out["senders"].values()),
        max(x["maximum_error"] for x in out["senders"].values()),
    )
