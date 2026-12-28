"""Acquire paid releases through two opposite shutters on the existing Level 3 guide."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
GUIDE = LAW / "experiments/particle_identification/matter/spin/turn_aperture"
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def acquire():
    prior = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    geometry = prior["design"]
    base = prepare(geometry["level"], stock=1)
    _, _, stars = runpy.run_path(str(GUIDE / "read.py"))["group_and_stars"]()
    apertures = {}
    for i, star in enumerate(stars):
        partner = next(j for j, other in enumerate(stars) if star.isdisjoint(other))
        if i < partner:
            apertures[str(i)] = {i, partner}
    apertures.update(all=set(range(12)), none=set())
    catcher, clock = geometry["detector"], geometry["clock"]
    books = {}
    for power, routes in enumerate(geometry["guides"][:2]):
        hands = base.hand.copy()
        doors = {int(u): v for u, v in geometry["tree"].items()} | {clock: catcher}
        for path in routes:
            for u, v in zip(path, path[1:]):
                assert doors.setdefault(u, v) == v
        for u, v in doors.items():
            hands[u] = list(base.near[u]).index(v)
        for name, opened in apertures.items():
            stock = base.stock.copy()
            stock[catcher] = 0
            for j, gate in enumerate(geometry["gates"]):
                stock[gate] = int(j in opened)
            mesh = replace(base, hand=hands, stock=stock, mask=np.zeros_like(base.mask))
            cold = Settlement(mesh).advance()
            for v in [*range(12), *([-1] if name == "all" else [])]:
                sources = [] if v == -1 else [geometry["sources"][v]]
                bank = reserve(cold, [*sources, clock])
                advance_reserved(bank, sources)
                assert bank.settled and not (bank.debit[clock] or bank.credit[clock])
                before = int(bank.credit.sum())
                advance_reserved(bank, [clock], limit=0)
                while not bank.debit[clock]:
                    bank.advance(limit=1)
                assert bank.credit.sum() == before + 1 and not bank.stock[mesh.sink]
                pages = {}
                for site in map(int, np.flatnonzero(bank.debit + bank.credit)):
                    assert prior["rosters"][str(site)] == [
                        base.near[site].tolist(),
                        base.priority[site].tolist(),
                    ]
                    pages[str(site)] = bank.words(site).tobytes().hex()
                books[f"{power}/{v}/{name}"] = pages
    return books


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions to verify the acquisition")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Two complete Level 3 guides, six opposite-pair apertures and controls reproduced."
    )
