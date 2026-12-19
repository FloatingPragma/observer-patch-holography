"""A clock constraint for a discrepancy carried more than once in a single write."""

import argparse
from itertools import groupby
import json

from . import flight, early, radius
from .read import HERE
from ..causal_clock import records


def transfers(info):
    m = flight.reader.layout(info)
    table = records.words(info, m)
    steps = set()
    for story in records.trace(m, table):
        for _, batch in groupby(story, key=lambda move: move[0]):
            moves = list(batch)
            for k in range(len(moves)):
                i = moves[k][2]
                path = []
                for move in moves[k:]:
                    j = move[3]
                    path.append(move[1])
                    steps.add((tuple(path), i if i != j else -1, j if i != j else -1))
    return [
        (edges, i if i >= 0 else None, j if j >= 0 else None)
        for edges, i, j in sorted(steps)
    ]


def report(generate):
    folder = HERE / "through"
    if generate:
        folder.mkdir(exist_ok=False)
    initial = json.loads((HERE / "early.json").read_bytes())
    rows = {}
    for key, info, tape, *_ in radius.receipts():
        pair, _, A, w, unit = early.design(info)
        constraints = transfers(info)
        path = folder / (key + ".json")
        if generate:
            proof = flight.solve(A, pair, constraints)["proof"]
            path.write_text(json.dumps(proof, separators=(",", ":")) + "\n")
        chk = flight.bound(A, pair, constraints, json.loads(path.read_bytes()))
        row = early.evaluate(w, unit, initial["cases"][key]["checks"].copy(), tape)
        if row != initial["cases"][key]:
            raise ArithmeticError("different early comparison")
        row["checks"]["directed"] = chk
        rows[key] = row
        print(key, early.combine([row])["directed"]["z"], flush=True)
    return dict(
        manifest=radius.PIN,
        checks={k: w["checks"]["directed"] for k, w in rows.items()},
        cases={k: early.combine([w])["directed"] for k, w in rows.items()},
        pool=early.combine(list(rows.values()))["directed"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    out = report(parser.parse_args().generate)
    (HERE / "directed.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out["pool"])
