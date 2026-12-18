"""Infer the two free mode weights from occupations and empty-helper questions."""

import argparse
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import period as p
from ..clockpath import probe

OUTPUT = p.c.HERE / "population.json"
SEED = 202612171815
N = 2**36
ERROR = sqrt(32/(2*N)) + 1e-9
PAIRS = tuple(combinations(range(8), 2))
MODE = np.array([1, -1, -1, 1, 1, -1, 1j, -1j])
BASIS = np.stack((np.ones(8), MODE), axis=1)/sqrt(8)


def questions():
    for i, j in PAIRS:
        k = next(x for x in range(8) if x not in (i, j))
        yield k, p.c.path.visit(i, k), p.c.path.visit(j, k)


def probabilities(name, root=None):
    if name not in ("neutral", "negative"):
        raise ValueError("Helper protocols require constant electric price")
    layers, free, _ = p.operators(name)
    visits = list(questions())
    routes = probe.radii.BALANCED
    extra = np.linalg.matrix_power(free, 64)
    code = probe.echo.basis(probe.echo.COMPLEMENT)
    arrays = []
    for seq in routes.values():
        start = probe.echo.strip(seq) @ code
        questions_at_stop = []
        for v in (start, extra @ start):
            q = list(abs(v)**2)
            for i, j in PAIRS:
                # The third seat is empty on the retained branch. All other
                # amplitudes go to orthogonal final outcomes.
                for a, b in ((i, j), (j, i)):
                    q.append(abs((v[a] + (1+1j)*v[b])/2)**2)
            questions_at_stop.append(q)
        arrays.append(questions_at_stop)
    probs = np.asarray(arrays)
    if root is not None:
        label, background, fields = p.CASES[name]
        program = dict(label=label, background=background, fields=fields,
                       delta=4 if name == "negative" else 0,
                       preparations=list(routes.values()), visits=visits,
                       repeat=[k for layer in layers for k in layer]*64)
        measured = p.c.run(root, dict(edges=p.EDGES, population=program))
        other = np.moveaxis(np.asarray(measured), 1, -1)
        np.testing.assert_allclose(other, probs, atol=1e-11, rtol=0)
        probs = other
    return probs @ np.diag(probe.echo.RHO)


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    counts = {}
    for name in ("neutral", "negative"):
        for route, tab in zip(probe.radii.BALANCED, probabilities(name, root), strict=True):
            for m, rates in zip((0, 64), tab, strict=True):
                probs = np.round(rates, 10)
                sites = rng.multinomial(N, probs[:8]).tolist()
                hits = rng.binomial(N, probs[8:]).tolist()
                counts[f"{name}_{route}_{m}"] = sites + hits
    return dict(manifest=p.c.reference.SHA, seed=SEED, trials=N, counts=counts)


def infer(counts):
    counts = np.asarray(counts)
    if (counts.shape != (64,) or min(counts) < 0 or max(counts) > N or
            sum(counts[:8]) != N):
        raise ValueError("Keep the full denominator and both helper orders for every pair")
    rates = counts/N
    density = np.diag(rates[:8]).astype(complex)
    for (i, j), (a, b) in zip(PAIRS, rates[8:].reshape(-1, 2), strict=True):
        real = a+b-0.75*(rates[i]+rates[j])
        imag = a-b+0.25*(rates[i]-rates[j])
        density[i, j] = real + 1j*imag
        density[j, i] = density[i, j].conjugate()
    pair = BASIS.conj().T @ density @ BASIS
    # The exact trace fixes the combined diagonal term. Each phase ratio
    # in the two equal-modulus vectors selects one real or imaginary part.
    base, odd = np.diag(pair).real
    width = 28*2/8*3.5*ERROR
    delta = np.array([-width, 0, width])
    if base <= width:
        raise ValueError("Unresolved uniform mode")
    return pair, (odd+delta)/(base-delta)


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "counts"}, indent=2)
    rows = [f'    "{name}": '+json.dumps(row) for name, row in doc["counts"].items()]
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
        raise ValueError("Check population replay")
    for key, counts in record["counts"].items():
        matrix, ratio = infer(counts)
        print(key, np.diag(matrix).real, ratio)
