"""Measure the finite return spectrum against two local references."""

import argparse
from hashlib import sha256
import json

import numpy as np

from .. import line
from . import experiment as e, source

HERE = e.HERE
OUTPUT = HERE / "fringes.json"
SEED = 202612171944
N = 2**60
GRID = 10**10
WINDOW = {"world": 64, "sphere": 1024}
SHIFTS = (1, 8, 64, 256)


def jobs(name, field):
    """Orient the first contact from the parking home toward line home zero."""
    n = source.SIZES[name][-1]
    row = source.entry(name, n)
    stock = dict(tag=5, background=4, initial=[-field-3, *row["initial"]])
    orders = ([0], [n-1], [j+1 for j in row["order"]])
    return [dict(**stock, order=order) for order in orders]


def restricted(entry):
    # All links stay internal. The inactive coupler is omitted only
    # from the matching, not the energy or the orbit.
    edges = entry["order"]
    n = len(entry["initial"])+1
    rest = sorted(set(range(n-1)) - set(edges))
    all_edges = edges+rest
    sector = line.sector(dict(entry, order=all_edges))
    where = np.argsort([w.index(5) for w in sector.words])
    ready, groups = [0]*n, []
    for k, i in enumerate(edges):
        layer = max(ready[i:i+2])
        if layer == len(groups):
            groups.append([])
        groups[layer].append(k)
        ready[i] = ready[i+1] = layer+1
    return np.stack([line.expm(-1j*sector._generator(m)[np.ix_(where, where)]) for m in groups])


def settings(name, field, root):
    requests = jobs(name, field)
    oph = [restricted(row) for row in requests]
    if root:
        active = list(line.collider(root, requests))
        for a, b in zip(active, oph, strict=True):
            np.testing.assert_allclose(a, b, atol=3e-13, rtol=0)
        return active
    return oph


def responses(name, field, root=None):
    pulse, idle, turns = settings(name, field, root)
    # P and the first line home are the two inputs to the last pulse.
    splitter = pulse[0, :2, :2]
    hold = np.diag(idle[0, :2, :2])
    step = {-3: 19, -2: 57 }[field]
    delays = hold[None, :]**(step*np.arange(4)[:, None])
    u = np.linalg.multi_dot(list(turns[::-1]))
    end = WINDOW[name]+max(SHIFTS)
    state = pulse[0, :, 1].copy()
    out = []
    for _ in range(end):
        # Column one is an initial negative on the line. Measure at P.
        out.append(abs(delays @ (state[:2]*splitter[0]))**2)
        state = u @ state
    # On a copied branch the two probabilities add before reading P.
    parked = np.eye(len(u))[:, 0]*splitter[0, 1]
    moving = np.eye(len(u))[:, 1]*splitter[1, 1]
    copied = abs(delays @ ((u@parked)[:2]*splitter[0]))**2
    copied += abs(delays @ ((u@moving)[:2]*splitter[0]))**2
    return np.asarray(out), copied


def sample(rng, centres):
    p = np.asarray(centres)/GRID
    return np.array([rng.binomial(2**48, row, size=(N >> 48, len(row))).sum(axis=0)
                     for row in p], dtype=np.int64)


def replay(root=None, saved=None):
    """The integer centres fix the random stream across math libraries."""
    rng = np.random.default_rng(SEED)
    for name in WINDOW:
        for field in (-3, -2):
            key = name+str(field)
            measured, copied = responses(name, field, root)
            probs = np.vstack([measured, copied])
            if saved is None:
                centres = np.rint(probs*GRID).astype(np.int64)
            else:
                centres = np.asarray(saved[key]["centres"])
                np.testing.assert_allclose(centres/GRID, probs, atol=7e-11, rtol=0)
            hits = sample(rng, centres)
            digest = sha256(hits.astype("<i8").tobytes()).hexdigest()
            if saved is not None:
                assert digest == saved[key]["hits"]
            yield key, dict(hits=digest, centres=centres.tolist()), hits


def generate(root):
    data = {k: row for k, row, _ in replay(root)}
    lines = []
    for k, row in data.items():
        lines.append(json.dumps(k)+': {"hits": "'+row["hits"]+'", "centres": [\n' +
                     ",\n".join(json.dumps(a) for a in row["centres"]) + "]}")
    OUTPUT.write_text("{\n"+",\n".join(lines)+"\n}\n", encoding="utf-8", newline="\n")


def observations():
    rng = np.random.default_rng(SEED)
    for key, row in json.loads(OUTPUT.read_bytes()).items():
        hits = sample(rng, row["centres"])
        assert sha256(hits.astype("<i8").tobytes()).hexdigest() == row["hits"]
        yield key, hits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        if not args.ldc:
            parser.error("Use a Collider checkout to generate the record.")
        generate(args.ldc)
    else:
        list(replay(args.ldc, json.loads(OUTPUT.read_bytes())))
