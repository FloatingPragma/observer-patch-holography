"""Parity alone, parity with a common trial identifier, and the sharp charge."""

import argparse
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure as m,
)

HERE = m.HERE
SITES = ((0, 1), (2, 3))


def differences(p, reference):
    return float(-(p - reference) @ np.log(reference))


def counter(g):
    return 2 * g[0, 1] - g[1, 1] - g[-1, 1]


def moments():
    words, _ = m.price.component()
    h, _, _, _, labels = m.local()
    idx = {w: i for i, w in enumerate(words)}
    uniform = np.eye(3)[labels] / np.sqrt(30)
    vectors = uniform @ np.linalg.eigh(uniform.T @ h @ uniform)[1]
    _, _, g2, g = m.mesh.grids(1024)
    values = []
    for grid in (g2, g):
        v = -2 * grid[1, 0]
        values.append((float(np.exp(-8 * v)), float(np.exp(-16 * (v + counter(grid))))))
    F, F12 = values[1]
    m.band.close(F, m.F)
    ops = []
    for pair in ([0], [1], [0, 1]):
        op = np.zeros_like(h)
        for i, w in enumerate(words):
            target = list(w)
            kicks = []
            for e in pair:
                a, b = SITES[e]
                t = m.band.k.swap_term(w[a], w[b])
                target[a], target[b] = t.left, t.right
                assert abs(t.flux) == 4
                kicks.append(t.flux)
            j = idx.get(tuple(target))
            if j is None:
                continue
            assert len(set(kicks)) == 1
            op[i, j] = F if len(pair) == 1 else F12
        m.band.close(op, op.T)
        ops.append(op)
    return vectors, ops, labels, values


def banks():
    vectors, ops, labels, blanks = moments()
    p = 0.5 + 0.5 / m.S
    settings = dict(
        low=[1, 0, 0],
        middle=[0, 1, 0],
        high=[0, 0, 1],
        matched=[1 - p, 0, p],
        half=[0.5, 0, 0.5],
        inside=[0.5, 1 / 3, 1 / 6],
    )
    result = {}
    for name, mix in settings.items():
        rho = (vectors * mix) @ vectors.T
        x, y, z = [float((rho * op).sum()) for op in ops]
        result[name] = dict(
            marginal=np.array([(1 + x) / 2, (1 - x) / 2, (1 + y) / 2, (1 - y) / 2]),
            paired=np.array(
                [(1 + a * x + b * y + a * b * z) / 4 for a in (1, -1) for b in (1, -1)]
            ),
            address=np.bincount(labels, weights=np.diag(rho)),
        )
    return result, blanks


def data():
    records, blanks = banks()
    response = {}
    for ref in ("low", "inside"):
        base = records[ref]
        beta = float(np.log(base["marginal"][0] / base["marginal"][1]))
        response[ref] = dict(beta=beta)
        for label, a, b in [
            ("rise", "high", "low"),
            ("same_work", "matched", "middle"),
            ("same_kick", "half", "middle"),
        ]:
            slopes = {
                k: differences(records[a][k], v) - differences(records[b][k], v)
                for k, v in base.items()
            }
            slopes["source"] = slopes["marginal"] / beta
            slopes["shell"] = m.LENGTH * slopes["source"]
            response[ref][label] = slopes
    return dict(
        blanks=blanks,
        records={
            key: {k: v.tolist() for k, v in row.items()} for key, row in records.items()
        },
        response=response,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    a = data()
    if parser.parse_args().verify:
        m.ruler.check(a, json.loads((HERE / "entropy.json").read_text()))
        print("Verified the separate and pooled bits and the sharp addresses.")
    else:
        print(json.dumps(a, indent=2, allow_nan=False))
