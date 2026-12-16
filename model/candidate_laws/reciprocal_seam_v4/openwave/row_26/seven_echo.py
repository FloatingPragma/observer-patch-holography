"""Two marked first returns with a shared sender and the same charge exterior."""

import hashlib
from itertools import pairwise
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector

OUT = Path(__file__).with_suffix(".json")
SOURCE = "9b46cf24f4e3543a19cc5f5d2af963a89c55e6ecbbde4819cd58b25ad55a0728"
NAMES = "XABCDEY"


def extract(path):
    raw = Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SOURCE
    row = json.loads(raw)
    out = {
        k: row[k]
        for k in (
            "manifest_sha256",
            "run",
            "release",
            "seed",
            "chart",
            "guide",
            "links",
            "den",
            "shots",
        )
    }
    out["strand_seven_sha256"] = SOURCE
    for h in ("P", "Q"):
        panel = row["arms"][h]
        counts = dict((tuple(y), n) for y, n in panel["releases"][1])
        out[h] = dict(
            pilot=[y[:4] for y in panel["pilot"]],
            first=[counts.get(tuple(y), 0) for y in panel["pilot"]],
        )
    return out


def guide(data):
    sites = data["guide"]
    priority = np.argsort([link[-1] for link in data["links"]])
    edges = list(pairwise(sites))
    s = Sector(
        [edges[k] for k in priority],
        dict.fromkeys(sites, 0) | {sites[0]: 1},
        [0] * len(edges),
    )
    mask = np.asarray(s.words)[:, [s.owners.index(i) for i in sites]].T
    return s, mask


def ratios(data, panel):
    values = 18 * np.array(data[panel]["pilot"]) / data["den"]
    assert np.max(abs(values - values.round())) < 1e-5
    edges = np.diff(values.round(), axis=0)
    pilots = edges[[1, 2, 4]]
    scaled = edges / np.sqrt(np.max(abs(pilots), axis=0))
    basis, _ = np.linalg.qr(scaled[[1, 2, 4]].T)
    return [
        round(float(np.linalg.norm(u[0]) / np.linalg.norm(u[1])), 12)
        for u in (scaled @ basis, scaled)
    ]


def report(data):
    s, seats = guide(data)
    gates = [expm(-1j * s._generator(m)) for m in s.layers]
    a = seats[1]

    def prob(v):
        return round(float(np.vdot(v, v).real), 12)

    def reply(far, ready):
        # Fresh launch at A. The B comparison first verifies A after XA.
        v = a.copy()
        if ready:
            v = a * (gates[0] @ v)
        home = []
        for tick in range(ready, ready + len(gates) + 1):
            v = gates[tick % len(gates)] @ v
            if tick == ready:
                v = v * seats[far]
                marked = prob(v)
            home.append(prob(v * a))
        return dict(ready=ready, far_write=ready + 1, far=marked, home=home)

    return dict(
        source=data,
        layers=[
            [
                NAMES[data["guide"].index(s.edges[k][0])]
                + NAMES[data["guide"].index(s.edges[k][1])]
                for k in layer
            ]
            for layer in s.layers
        ],
        first_from_X=[prob(w * s.evolve(len(gates))) for w in seats],
        rulers={h: ratios(data, h) for h in ("P", "Q")},
        AX=reply(0, 0),
        AB=reply(2, 1),
    )


if __name__ == "__main__":
    source = (
        extract(sys.argv[1])
        if len(sys.argv) > 1
        else json.loads(OUT.read_bytes())["source"]
    )
    print(json.dumps(report(source), indent=2))
