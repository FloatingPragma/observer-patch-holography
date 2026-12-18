"""Look for the two-bank phase in a sharp launch followed by free v5 release."""

import argparse
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import contacts as c

OUTPUT = c.HERE / "period.json"
SEED = 202612171814
N = 2**32
ERROR = sqrt(32/(2*N)) + 1e-9
EDGES = c.programs()["edges"]
BANKS = ((0, 2), (4, 6))
CASES = {"neutral": (4, 0, c.FIELDS), "negative": (5, 1, (-2,)*7),
         "changed": (5, 1, (-1,)*7)}
WEIGHTS = np.ones(128, dtype=np.int64)
for _ in range(3):
    WEIGHTS = np.convolve(WEIGHTS, np.ones(128, dtype=np.int64))
WINDOW = WEIGHTS / (128**4 / 4)  # conditional on the residue


def priority():
    c.registered()
    ranks = c.path.p.registration()["rank_field"]
    order = [ranks.get(f"{a}-{b}", ranks.get(f"{b}-{a}"))[0] for a, b in c.path.EDGES]
    assert len(set(order)) == 7
    return order


def operators(name):
    label, bg, fields = CASES[name]
    seq = sorted(range(7), key=priority().__getitem__)
    seats = c.path.HOMES
    opening = {h: label if i == 0 else bg for i, h in enumerate(seats)}
    reg = c.path.p.law.Sector([c.path.EDGES[k] for k in seq], opening, [fields[k] for k in seq])
    index = np.argsort([seats.index(reg.owners[w.index(label)]) for w in reg.words])
    assert len(index) == 8

    def turn(layers):
        m = np.eye(8)
        for group in layers:
            g = reg._generator(group)[np.ix_(index, index)]
            m = expm(-1j*g) @ m
        return m

    free = turn(reg.layers)
    both = turn([[seq.index(k) for k in bank] for bank in BANKS])
    layers = [[seq[k] for k in group] for group in reg.layers]
    return layers, free, both


def probabilities(name, offset, root=None):
    layers, free, both = operators(name)
    v = np.linalg.matrix_power(free, offset)[:, 0]
    out = np.zeros((2, 4, 8))
    for j, p in enumerate(WINDOW):
        out[:, j % 4] += p*abs(np.array([v, both @ v]))**2
        v = free @ v
    np.testing.assert_allclose(out.sum(axis=-1), 1, atol=1e-11, rtol=0)
    if root is not None:
        label, background, fields = CASES[name]
        query = dict(layers=layers, weights=WINDOW.tolist(), offset=offset,
                     label=label, background=background, fields=fields)
        other = np.array(c.run(root, dict(edges=EDGES, period=query)))
        np.testing.assert_allclose(out, other, atol=1e-11, rtol=0)
        out = other
    return out


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    shots = {}
    for name in CASES:
        for offset in (0, 1024):
            probs = probabilities(name, offset, root)
            shots[f"{name}_{offset}"] = [
                [rng.multinomial(N, row).tolist() for row in bank] for bank in np.round(probs, 10)
            ]
    return dict(manifest=c.reference.SHA, seed=SEED, trials=N, ranks=priority(), counts=shots)


def read(rows):
    counts = np.asarray(rows)
    if counts.shape != (2, 4, 8) or np.any(counts < 0) or not np.all(counts.sum(axis=-1) == N):
        raise ValueError("Check every terminal seat, both endpoints and all four residues")
    return (counts[:, 0]-counts[:, 2]+1j*(counts[:, 1]-counts[:, 3]))/(4*N)


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "counts"}, indent=2)
    rows = []
    for key, banks in doc["counts"].items():
        body = ",\n".join("      "+json.dumps(a) for a in banks)
        rows.append(f'    "{key}": [\n{body}\n    ]')
    return head[:-2]+',\n  "counts": {\n'+",\n".join(rows)+"\n  }\n}\n"


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    record = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(render(record), encoding="utf-8", newline="\n")
    elif render(record) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check the two period windows")
    print(record["ranks"], operators("neutral")[0])
    for key, rows in record["counts"].items():
        a, b = read(rows)
        print(key, np.round(64*a, 5), max(abs(b+1j*a)))
