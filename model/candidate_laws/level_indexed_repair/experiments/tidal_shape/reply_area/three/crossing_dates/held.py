"""Fresh hand seeds for the two-bit clearance and crossing prediction."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parents[1]


def collect():
    native = run_path(str(HERE / "acquire.py"))
    extras = run_path(str(HERE / "moved_acquire.py"))["EXTENSIONS"]
    templates = json.loads(decompress((HERE / "busy.json.gz").read_bytes()))
    entries = []
    for t in templates:
        depth = t["depth"]
        if depth != 2:
            continue
        n = t["level"]
        for seed in range(1494, 1510):
            a, ids = native["setup"](n, t["priority"], "long", extras[n][:depth], seed)
            a.stock[ids[-1]] = t["stock"][-1]
            assert ids == t["sites"] and a.near[ids].tolist() == t["doors"]
            assert (
                a.priority[ids].tolist() == t["incoming"]
                and a.stock[ids].tolist() == t["stock"]
            )
            row = native["measure"](a, ids, "long", False)
            assert row == native["measure"](a, ids, "long", True)
            row.update(
                seed=seed,
                first=a.hand[ids].tolist(),
                level=n,
                priority=t["priority"],
                depth=depth,
            )
            entries.append(row)
    assert len(entries) == 64
    return json.dumps(entries, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    path = Path(__file__).with_name("held.json.gz")
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("All 64 fresh books match.")
