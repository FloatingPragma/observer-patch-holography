"""Preserve local prefixes of three separate groups and the sealed destination."""

from dataclasses import replace
from itertools import groupby
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "vary.py"))
A, G = LAB["A"], LAB["G"]
PANELS = run_path(str(HERE / "panels.py"))["PANELS"]


def prefix(words):
    n = 0
    data = bytearray()
    for incoming, group in groupby(words, lambda b: (b & 7) >= 3):
        n += incoming
        if n > 900:
            break
        data.extend(group)
    return data.hex()


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (48131, 48611):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            near = {u: a.near[u].tolist() for u in range(a.sink) if a.active[u]}
            names = [h for panel in PANELS for h in panel]
            assert len(set(names + [408])) == 16
            settings = [("ordinary", 4, {}), ("low", 2, {})]
            settings.extend((tag, 4, d) for tag, _, d in G["changes"](near))
            arms = {}
            for tag, initial, extra in settings:
                stock = a.stock.copy()
                for u in near:
                    stock[u] = initial+extra.get(u, 0)
                bank = LAB["settle"](replace(a, stock=stock))
                arms[tag] = dict(digest=bank.fingerprint(),
                                 words={u: prefix(bytes(bank.words(u))) for u in names},
                                 receiver=bytes(bank.words(408)).hex())
            print(seed, flip, len(arms), flush=True)
            yield dict(seed=seed, reverse=flip, arms=arms, roster={
                h: [near[h], a.priority[h].tolist()] for h in names + [408]
            })


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "panels.json.gz", list(capture()), bool(sys.argv[1:]))
