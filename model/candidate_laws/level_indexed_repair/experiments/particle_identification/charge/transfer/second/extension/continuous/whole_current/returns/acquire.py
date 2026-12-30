"""Native single-admission receipts and price challenges at every active cut."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "acquire.py"))
physical = parent["PHYSICAL"]
record = parent["NATIVE"]["base"]["record"]
HOMES = (33360944, 32674410, 32674382, 32674326, 32676866, 32676882)


def collect(width, controls=False):
    guides = [t["guide"] for t in json.loads((HERE / "guides.json").read_text())]
    if controls:
        guides = json.loads((HERE / "controls.json").read_text())
    mesh, ids = parent["apparatus"](
        guides + [[u, *physical.chart(u)] for u in HOMES], width
    )
    results = []
    for reverse in (False, True):
        roster = {}
        order = np.sort(mesh.near, axis=1)
        if reverse:
            order[order == mesh.sink] = -1
            order = np.sort(order, axis=1)[:, ::-1].copy()
        order[order == mesh.sink] = -1

        def prepare(path, vacant=None, source=None):
            stock = np.zeros_like(mesh.stock)
            hand = np.zeros_like(mesh.hand)
            for u in set(path) - {vacant}:
                stock[ids[u]] = 1
            for u, v in reversed(list(zip(path, path[1:]))):
                hand[ids[u]] = physical.chart(u).index(v)
            cold = physical.Settlement(
                replace(
                    mesh,
                    stock=stock,
                    hand=hand,
                    priority=order,
                    mask=np.zeros_like(mesh.mask),
                )
            ).advance()
            assert cold.settled and not cold.credit.any() and not cold.debit.any()
            return record(
                cold,
                ids,
                sorted(set(path)),
                roster,
                [path[0] if source is None else source],
            )

        if controls:
            matched = [[prepare(p), prepare(p, source=p[1])] for p in guides]
            results.append(dict(reverse=reverse, roster=roster, matched=matched))
            continue
        flights = [prepare(p) for p in guides]
        turns = {}
        for u in HOMES:
            contacts = physical.chart(u)
            for first in range(3):
                path = [u]
                for k in range(3):
                    path.extend((contacts[(first + k) % 3], u))
                turns[f"{u}/{first}"] = [prepare(path), prepare(path, path[-2])]
        results.append(
            dict(reverse=reverse, roster=roster, flights=flights, turns=turns)
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    data = collect(4, args.controls)
    assert data == collect(7, args.controls)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / ("controls.json.gz" if args.controls else "books.json.gz")
    if args.record:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "All controls match."
        if args.controls
        else "All flights, returns and vacancies match."
    )
