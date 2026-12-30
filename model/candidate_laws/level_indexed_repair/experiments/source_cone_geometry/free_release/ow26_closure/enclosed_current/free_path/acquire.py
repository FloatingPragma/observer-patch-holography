"""Acquire independent source and probe books in separate calibration and held runs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def shot(bank, u, dose, reverse=False, first=False):
    funds = {u: dose}
    after = A["reserve"](bank, funds)
    A["advance_reserved"](after, funds, limit=1 if first else -1, reverse=reverse)
    if first and not after.settled and after.debit[u] == bank.debit[u]:
        A["advance_reserved"](after, limit=1, reverse=reverse)
    assert first or after.settled
    touched = np.flatnonzero(
        (after.credit != bank.credit) | (after.debit != bank.debit)
    )
    pages = {}
    for v in map(int, touched):
        cut = bank.credit[v] + bank.debit[v]
        pages[str(v)] = after.words(v)[cut:].tobytes().hex()
    return after, pages


def experiment(mode):
    originals = load(HERE.parent / "books.json.gz")
    displaced = load(HERE.parent / "projected/neighbours.json.gz")
    result = {}
    for key, panel in originals.items():
        level, seed = map(int, key.split("/"))
        mesh = A["prepare"](level, seed=seed)
        depths = A["layers"](mesh)
        stock = np.zeros_like(mesh.stock)
        stock[list(depths)] = 1
        bank = A["Settlement"](
            replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
        ).advance()
        sources = [0, *map(int, mesh.near[0])]
        buyers = [
            min(u for u, depth in depths.items() if depth == r) for r in (2, 3, 4, 5)
        ]
        training, checks = {}, {}
        filled_region = set(depths)
        for s in sources:
            for q in (24, 96):
                if s == 0 or s == panel["displaced"]:
                    name = "central" if s == 0 else "displaced"
                    original = panel["books"][f"{name}/{q}"]
                else:
                    original = displaced[key][str(s)][str(q)]
                filled_region.update(map(int, original))
                if mode == "held":
                    active, pulses = shot(bank, s, q)
                    assert pulses == original
                for v in buyers:
                    label = f"{s}/{q}/{v}"
                    if mode == "held":
                        _, pages = shot(active, v, 1)
                        assert pages == shot(active, v, 1, reverse=True)[1]
                        checks[label] = pages
                    else:
                        blank, first_book = shot(bank, v, 1)
                        _, pulse = shot(blank, s, q)
                        training[label] = [first_book, pulse]
        if mode == "held":
            result[key] = checks
        else:
            neighbours = {
                int(v) for u in filled_region for v in mesh.near[u] if v != mesh.sink
            }
            shops = filled_region | neighbours
            bids = {}
            used = set(shops)
            for u in sorted(shops):
                one = shot(bank, u, 1, first=True)[1]
                two = None if one else shot(bank, u, 2, first=True)[1]
                bids[str(u)] = [one, two]
                used.update(map(int, one or two))
            for books in training.values():
                for pages in books:
                    used.update(map(int, pages))
            roster = {
                str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
                for u in sorted(used)
            }
            result[key] = dict(
                trials=training,
                bids=bids,
                roster=roster,
                buyers=buyers,
                sources=sources,
            )
        print(mode, key, len(training or checks), flush=True)
    return result


if __name__ == "__main__":
    opts = sys.argv[1:]
    if (
        not __debug__
        or not opts
        or opts[0] not in ("training", "held")
        or opts[1:] not in ([], ["--record"])
    ):
        raise SystemExit(
            "Use assertions; select training or held, with optional --record."
        )
    mode = opts[0]
    data = json.dumps(experiment(mode), sort_keys=True, separators=(",", ":")).encode()
    output = HERE / (mode + ".json.gz")
    if opts[1:]:
        with output.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(output.read_bytes()) == data
