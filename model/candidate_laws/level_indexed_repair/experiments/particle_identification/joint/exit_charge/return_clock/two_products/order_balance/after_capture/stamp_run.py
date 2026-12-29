"""Read the native clock slot of the high reference at its first receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))


def register(cold, ids, sites, peer, tag):
    """Put the even reader in the first home, preserving both lanes and all contacts."""
    base = cold.a
    even, odd = sorted((ids[sites[peer]], ids[sites[8]]), key=lambda u: u % 2)
    assert even % 2 == 0 and odd % 2 == 1
    f = np.arange(base.sink + 1, dtype=np.int32)
    names = base.names.copy()
    if even:
        f[[0, 1, even, even+1]] = [even, even+1, 0, 1]
        names[0], names[even//2] = names[even//2], names[0]
    p = base.priority[f]
    # The outer chart includes dormant labelled homes. No inherited bit
    # participates in the original payments on this mounting.
    assert not base.mask[[ids[u] for u in sites[:6]]].any()
    mask = np.zeros_like(base.mask)
    if tag is not None:
        mask[ids[sites[tag]]] = 1
    opening = replace(
        base, names=names, near=f[base.near[f]], priority=np.where(p < 0, -1, f[p]),
        active=base.active[f], hand=base.hand[f], stock=base.stock[f],
        mask=mask[f], sources=[] if tag is None else [int(f[ids[sites[tag]]])],
        bea=int(f[odd]),
    )
    mapped = {u: int(f[k]) for u, k in ids.items()}
    for u in sites:
        assert base.address(ids[u]) == opening.address(mapped[u])
    return type(cold)(opening).advance(), mapped


def sample(level, width):
    records = []
    for reverse in (False, True):
        base, ids, sites, roster = LAB["mounting"](level, width, reverse)
        settings = [(i, None) for i in range(12) if sites[i] % 2 != sites[8] % 2]
        settings += [(2, i) for i in range(6)]
        results = {}
        for peer, tag in settings:
            cold, local = register(base, ids, sites, peer, tag)
            station = local[sites[8]]
            side = int(station == cold.a.bea)
            assert station == (0, cold.a.bea)[side]
            assert local[sites[peer]] == (0, cold.a.bea)[1-side]

            def read(bank):
                return bank.front[side, :bank.credit[station]].tolist()

            row = LAB["forks"](cold, local, sites, roster, read)
            assert row["cold"] == row["captured"] == []
            results[f"{peer}/{tag}"] = dict(prefix=row["prefix"], runs=row["runs"])
        records.append(results)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {1: sample(1, 3), 202: sample(202, 3)}
    assert data[202] == sample(202, 6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "stamps.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both clock mountings reproduce at both widths and on complete Level 1.")
