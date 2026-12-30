"""Add a second pulse to the live settlement and price the stores on copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
np = A["np"]


def pay(bank, site, dose):
    grant = {site: dose}
    child = A["reserve"](bank, grant)
    A["advance_reserved"](child, grant)
    before = bank.credit + bank.debit
    new = {}
    for u in map(int, np.flatnonzero(child.credit + child.debit > before)):
        new[str(u)] = child.words(u)[before[u] :].tobytes().hex()
    return child, new


def panel(level, seed):
    mesh = A["prepare"](level, seed=seed)
    depths = A["layers"](mesh)
    stores = [min(u for u, d in depths.items() if d == radius) for radius in (2, 3, 4)]
    used = set(depths)
    rows = []
    for mask in range(8):
        stock = np.zeros_like(mesh.stock)
        stock[list(depths)] = 1
        for i, u in enumerate(stores):
            stock[u] = 1 - ((mask >> i) & 1)
        opening = A["replace"](mesh, stock=stock, mask=np.zeros_like(mesh.mask))
        before = A["Settlement"](opening).advance()
        after, first = pay(before, 0, 96)
        end, second = pay(after, 0, 24)
        # Source and three detector assays are separate purchases on copies of the named cuts.
        bids = {}
        for name, bank in (("before", before), ("after", after), ("end", end)):
            for u in (0, *stores):
                for dose in (1, 2):
                    _, bids[f"{name}/{u}/{dose}"] = pay(bank, u, dose)
        for pages in (first, second, *bids.values()):
            used.update(map(int, pages))
        rows.append(dict(first=first, second=second, bids=bids))
    return dict(
        sink=mesh.sink,
        sites=stores,
        rows=rows,
        roster={
            str(u): [list(map(int, mesh.near[u])), list(map(int, mesh.priority[u]))]
            for u in sorted(used)
        },
    )


def main():
    record = sys.argv[1:] == ["--record"]
    if not __debug__ or (sys.argv[1:] and not record):
        raise SystemExit("Enable assertions. Use --record for the first acquisition.")
    data = {
        f"{level}/{seed}": panel(level, seed)
        for level in (2, 3, 202)
        for seed in (1477, 2026)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "stores.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("48 two-pulse preparations with independent bids")


if __name__ == "__main__":
    main()
