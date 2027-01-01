"""One opening budget, no later grants. Check both native traversal orders."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))["A"]


def collect():
    results = []
    for inlet, path, extra in (
        (6, [65, 70, 67, 88], 900000),
        (10, [1, 32, 97, 128], 2000000),
    ):
        for priority in (False, True):
            a, ids = A["setup"](2, priority, "long", path, seed=1492)
            stock = a.stock.copy()
            stock[ids[-1]] = 1 + extra
            a = replace(a, stock=stock)
            row = A["measure"](a, ids, "long", False)
            assert row == A["measure"](a, ids, "long", True)
            row.update(
                kind="long",
                level=2,
                seed=1492,
                priority=priority,
                inlet=inlet,
                sites=ids,
                addresses=[a.address(v) for v in ids],
                sink=a.sink,
                doors=a.near[ids].tolist(),
                incoming=a.priority[ids].tolist(),
                first=a.hand[ids].tolist(),
                stock=a.stock[ids].tolist(),
            )
            results.append(row)
            slot = 3 + row["incoming"][inlet].index(ids[12])
            print(
                "Inlet",
                inlet,
                priority,
                "entrances",
                bytes.fromhex(row["words"][inlet]).count(slot),
                flush=True,
            )
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    data = collect()
    path = HERE / "inlets.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(data, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == data
    print("All four releases agree.")
