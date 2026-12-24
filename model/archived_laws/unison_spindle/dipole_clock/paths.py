"""An appointment's two partners are ready only when both preceding slots have finished."""

import json
import numpy as np

from . import flight
from .read import HERE, estimate
from ..causal_clock import records


def chains(m):
    ready = [[(i, ())] for i in range(m.n)]
    for group in m.visits:
        for e in group:
            i, j = m.pair[e]
            ready[i] = ready[j] = [
                (home, path + (int(e),)) for home, path in ready[i] + ready[j]
            ]
    for end, choices in enumerate(ready):
        for start, path in choices:
            yield start, end, path


def budgets(m, tab, kind):
    raw = flight.inequalities(m, tab, kind)
    active = (tab[:, :, 0] != tab[:, :, 2]) & ((tab[:, :, 0] + tab[:, :, 1]) % 2 == 1)
    extra = set()
    for a, b, path in chains(m):
        edges = path
        if kind == "swaps":
            seen = active[:, path]
            first = seen.sum(axis=1).argmax()
            edges = tuple(e for e, x in zip(path, seen[first]) if x)
        if a != b:
            extra.add((edges, a, b))
        elif edges:
            extra.add((edges, -1, -1))
    return raw + [
        (edges, a if a >= 0 else None, b if b >= 0 else None)
        for edges, a, b in sorted(extra)
    ]


def comparison(info, tape, proof=None):
    m, tab, D, Q, U, W, A = flight.ledger(info)
    rows = {k: budgets(m, tab, k) for k in ("all", "swaps")}
    data = {}
    for stat in ("level", "change"):
        if stat == "change":
            forecast = Q @ U
            W = np.rint((forecast - forecast[:-1].mean(0)) * flight.UNIT).astype(
                np.int64
            )
            W[-1] = 0
            W[-2] -= W.sum(0)
            A = 2 * (Q.T @ W)
        w = (W / flight.UNIT) @ (D.T @ U).T
        y = estimate(w, tape["close"])
        u = estimate(w[:-1], (tape["lo"][1:] + tape["hi"][1:]) / 2)
        row = dict(
            meter=y["y"] + u["y"],
            var=y["var"] + u["var"],
            unit=float((A * U).sum() / flight.UNIT),
        )
        for k in rows:
            if proof is None:
                result = flight.solve(A, m.pair, rows[k])
                row[k] = result
            else:
                saved = proof[stat][k]
                bound = flight.bound(A, m.pair, rows[k], saved["proof"])
                if bound != saved["check"]:
                    raise ValueError("incorrect certificate")
                row[k] = bound
        data[stat] = row
    return data


def summary(data):
    out = {}
    for stat in ("level", "change"):
        y, var, unit = [sum(r[stat][k] for r in data) for k in ("meter", "var", "unit")]
        row = dict(value=y, se=np.sqrt(var), unit=unit)
        for k in ("all", "swaps"):
            C = [r[stat][k] for r in data]
            total = sum(c["numerator"] / (flight.UNIT * c["scale"]) for c in C)
            residual = sum(c["intercept"] / c["scale"] for c in C)
            row[k] = dict(bound=total, z=(y - total) / np.sqrt(var), residual=residual)
        out[stat] = row
    return out


def run(make=False):
    folder = HERE / "ordered"
    if make:
        folder.mkdir(exist_ok=False)
    cases = {}
    for key, info, tape, *_ in records.receipts():
        path = folder / (key + ".json")
        if make:
            path.write_text(
                json.dumps(
                    comparison(info, tape), separators=(",", ":"), allow_nan=False
                )
                + "\n"
            )
        cases[key] = comparison(info, tape, json.loads(path.read_bytes()))
        print(key, flush=True)
    return dict(
        manifests=records.PINS,
        results=cases,
        originals=summary(list(cases.values())[:4]),
        replicas=summary(list(cases.values())[4:]),
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate", action="store_true")
    out = run(p.parse_args().generate)
    (HERE / "paths.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out["replicas"])
