"""Collect ordinary receipts on nested cuts and buy ranges on restored preparations."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def layers(mesh):
    depths = {0: 0}
    for radius in range(1, 6):
        outer = {
            int(v) for u, d in depths.items() if d == radius - 1 for v in mesh.near[u]
        }
        assert mesh.sink not in outer
        depths.update({v: radius for v in outer - depths.keys()})
    return depths


def purchase(bank, buyer, dose):
    grant = {buyer: dose}
    child = reserve(bank, grant)
    advance_reserved(child, grant)
    return {
        str(u): child.words(u).tobytes().hex()
        for u in map(int, np.flatnonzero(child.credit + child.debit))
    }


def panel(level, seed):
    mesh = prepare(level, seed=seed)
    depths = layers(mesh)
    hole = min(u for u, d in depths.items() if d == 3)
    displaced = min(u for u, d in depths.items() if d == 1)
    stock = np.zeros_like(mesh.stock)
    stock[list(depths)] = 1
    mask = np.zeros_like(mesh.mask)
    bank = Settlement(replace(mesh, stock=stock, mask=mask)).advance()
    reduced = stock.copy()
    reduced[hole] = 0
    vacant = Settlement(replace(mesh, stock=reduced, mask=mask)).advance()
    books, ruler = {}, {}
    for name, opening, site in (
        ("central", bank, 0),
        ("displaced", bank, displaced),
        ("store", vacant, 0),
    ):
        for dose in (0, 24, 96):
            books[f"{name}/{dose}"] = purchase(opening, site, dose)
    for name, opening in (("full", bank), ("empty", vacant)):
        for dose in (1, 2):
            books[f"bid-{name}/{dose}"] = purchase(opening, hole, dose)
    for site in sorted(u for u, d in depths.items() if d >= 2 or u == 0):
        for dose in (24, 96):
            ruler[f"{site}/{dose}"] = purchase(bank, site, dose)
    used = set(depths)
    for pages in (*books.values(), *ruler.values()):
        used.update(map(int, pages))
    roster = {
        str(u): [list(map(int, mesh.near[u])), list(map(int, mesh.priority[u]))]
        for u in sorted(used)
    }
    return dict(
        sink=mesh.sink,
        names={str(u): str(2 * mesh.names[u // 2] + u % 2) for u in sorted(used)},
        roster=roster,
        store=hole,
        displaced=displaced,
        books=books,
        ruler=ruler,
    )


def main():
    record = sys.argv[1:] == ["--record"]
    if not __debug__ or (sys.argv[1:] and not record):
        raise SystemExit("Enable assertions. Use --record for the first acquisition.")
    output = HERE / "books.json.gz"
    panels = {
        f"{level}/{seed}": panel(level, seed)
        for level in (2, 3, 202)
        for seed in (1477, 2026)
    }
    content = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with output.open("xb") as f:
            f.write(gzip.compress(content, mtime=0))
    assert gzip.decompress(output.read_bytes()) == content
    print(f"{len(panels)} native panels verified")


if __name__ == "__main__":
    main()
