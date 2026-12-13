"""Recover a common radial field term without an isolated charge trial."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess

import sympy as sp

from . import measure as p

OUT = p.HERE / "radial.json"
ROUTES = {2: [], 3: [2], 4: [2, 3], 8: [8]}


def decode(compares):
    # Only local records and the signed, known transport paths enter here.
    h, prices, gaps = {}, {}, []
    for i, row in compares.items():
        e, f, g, k = [sp.Matrix(list(map(sp.Rational, x))) for x in row["waits"]]
        h[i] = (3 * e - 4 * f + 3 * g) / 2
        assert k == 2 * h[i] / 3 + 4 * g / 3 - f
        prices[i] = e.dot(e) / 36 - sp.Rational(row["B"]) ** 2 / 24
    for i, j in combinations(compares, 2):
        delta = h[j] - h[i]
        drop = sum(delta[t] for t in ROUTES[j]) - sum(delta[t] for t in ROUTES[i])
        gaps.append(drop / 9)
    n = len(h)
    upper = sum(prices.values()) / n - sum(gaps) / n**2
    return prices, gaps, upper


def run(collider=None):
    pair = json.loads(p.OUT.read_text())
    if collider:
        p.authenticate(collider)
    rates = {}
    for i, path in ROUTES.items():
        args = dict(pair["apparatus"], order=[7, *path])
        e = sp.Matrix(list(map(sp.Rational, args["initial"])))
        labels = args["stocks"].copy()
        for t in args["order"]:
            x, y = p.EDGES[t]
            move = p.native.swap_term(labels[x], labels[y])
            labels[x], labels[y] = move.left, move.right
            assert move.flux == (1 if t == 7 else 4)
            e[t] += move.flux
        assert labels[i] == 5 and labels[0] == 5
        b = sp.S.Zero
        trace = []
        for _ in range(4):
            trace.append(list(map(str, e)))
            b -= p.C.dot(e) / 3
            if len(trace) == 1:
                first = b
            e += p.C * b / 3
        rates[i] = dict(waits=trace, B=str(first))
        if collider:
            trial = json.loads(
                subprocess.check_output(
                    ["node", p.HERE / "meter.mjs", collider, "waits"],
                    input=json.dumps(args).encode(),
                )
            )[-1]
            assert trial["stocks"] == labels
            assert {k: trial[k] for k in rates[i]} == rates[i]
    w, d, result = decode(rates)
    assert result == sp.Rational(1, 12) < min(w.values())
    return dict(
        manifest_sha256=p.l.MANIFEST,
        sites=p.SITES,
        order=[p.SITES[i] for i in rates],
        records=[dict(owner=p.SITES[i], **x) for i, x in rates.items()],
        prices=list(map(str, w.values())),
        distance_squares=list(map(str, d)),
        mean_price=str(sum(w.values()) / 4),
        supplier=str(sum(d) / 16),
        radial=str(result),
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert body == OUT.read_text()
    print("Four relative responses and six voltages verified.")
