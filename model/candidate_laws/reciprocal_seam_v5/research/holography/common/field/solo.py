"""Two independent field readers with one local counter apiece."""

import argparse
import json
import sys
from math import log, sqrt
from pathlib import Path

import numpy as np

from .check import HERE, LEAF, C, N, compare, operation, physical, trees
from .counts import SHOTS, local_copy, source_table
from .menu import real
from .reader import read, rounded

OBS = (C, LEAF)


def panel(routes, sensor=None):
    sites = routes[0][0][0]
    p = []
    for tree, U in routes:
        if sensor is None:
            for t in [157, 197]:
                V = np.linalg.matrix_power(U, t if t == 157 else t - 5)
                blocks = np.einsum("ij,ik->ijk", V.conj(), V)
                if t == 197:
                    i = sites.index(1119)
                    mask = np.arange(N) != i
                    blocks[:, mask, i] = 0
                    blocks[:, i, mask] = 0
                    before = np.linalg.matrix_power(U, 5)
                    blocks = before.conj().T @ blocks @ before
                p.extend(blocks)
        else:
            b = sites.index(sensor)
            for n in range(128):
                w = np.linalg.matrix_power(U, n)[b]
                p.append(np.outer(w.conj(), w))
    if sensor is not None:
        w = np.linalg.matrix_power(routes[0][1], 1 if sensor == C else 2)[b]
        Q = np.outer(w.conj(), w)
        Q[b, np.arange(N) != b] = 0
        Q[np.arange(N) != b, b] = 0
        p.append(Q)
    return np.stack(p)


def draw(held, sample):
    routes = [(t, physical(t)[0]) for t in trees()]
    cases = source_table(routes[0][0][0])
    rho = np.stack(list(cases.values()))
    seed = 2026121711 + int(held)
    rng = np.random.default_rng(seed)
    packet = {
        "manifest": compare.PIN,
        "plan": compare.digest(HERE / "SOLO.md"),
        "trials": SHOTS,
        "seed": seed,
    }
    for sensor in [None] if held else OBS:
        E = panel(routes, sensor)
        values = np.einsum("kij,tji->kt", rho, E)
        assert (
            np.max(abs(values.imag)) < 1e-11
            and values.real.min() > -1e-10
            and values.real.max() < 1 + 1e-10
        )
        packet[str(sensor)] = [
            [int(sample(rng, SHOTS, np.array([p, 1 - p]))[0]) for p in row]
            for row in values.real.clip(0, 1)
        ]
    if held:
        packet["keys"] = list(cases)
        packet["forecast"] = compare.digest(HERE / "solo_forecast.json")
    return packet


def predict():
    record = read("solo_opening")
    assert record["manifest"] == compare.PIN and record["plan"] == compare.digest(
        HERE / "SOLO.md"
    )
    routes = [(t, operation(t)) for t in trees()]
    out = {"opening": compare.digest(HERE / "solo_opening.json")}
    B = real(panel(routes))
    eps = sqrt(log(2 * 8192 / 0.001) / (2 * record["trials"]))
    for b in OBS:
        a = str(b)
        X = real(np.concatenate([panel(routes, b), np.eye(N)[None]]))
        W = B @ np.linalg.pinv(X)
        assert np.max(abs(W @ X - B)) < 1e-9
        y = np.array(record[a]) / record["trials"]
        Y = np.column_stack([y, np.ones(len(y))]) @ W.T
        bound = eps * np.sqrt(1 + (W[:, :-1] ** 2).sum(axis=1)) + 1e-7
        out[a] = {
            "values": rounded(Y),
            "bound": rounded(bound),
            "smin": rounded(np.linalg.svd(X, compute_uv=False)[-1]),
        }
    return out


def assess():
    held = read("solo_held")
    assert held["forecast"] == compare.digest(HERE / "solo_forecast.json")
    forecast = read("solo_forecast")
    measured = np.array(held["None"]) / held["trials"]
    out = {
        "manifest": compare.PIN,
        "held": compare.digest(HERE / "solo_held.json"),
        "forecast": held["forecast"],
        "risk": 0.001,
        "cases_per_observer": measured.size,
    }
    for b in OBS:
        item = forecast[str(b)]
        expected = np.array(item["values"])
        bound = np.array(item["bound"])
        err = abs(expected - measured)
        assert (err < bound).all()
        failed = abs(expected - np.roll(measured, 30, axis=1)) > bound
        assert failed.any()
        out[str(b)] = {
            "max_error": rounded(err.max()),
            "max_allowance": rounded(bound.max()),
            "max_fraction": rounded((err / bound).max()),
            "tree_swap_misses": int(failed.sum()),
            "smallest_singular": item["smin"],
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["opening", "forecast", "held", "results"])
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--check", action="store_true")
    opts = parser.parse_args()
    name = "solo_" + opts.stage
    fn = HERE / (name + ".json")
    if opts.stage in ("opening", "held"):
        if opts.check:
            sample = local_copy
        else:
            sys.path.insert(0, str(opts.collider / "science" / "paired_space"))
            from beacon_calibration import sample
        obj = draw(opts.stage == "held", sample)
    else:
        obj = predict() if opts.stage == "forecast" else assess()
    if opts.check:
        assert obj == read(name)
        print(name, "verified")
    else:
        with fn.open("x") as f:
            json.dump(obj, f, indent=2 if name == "solo_results" else None)
            f.write("\n")
        print(name, compare.digest(fn))


if __name__ == "__main__":
    main()
