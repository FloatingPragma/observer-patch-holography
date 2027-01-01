"""Fresh hand seeds for the two shortest free feeders."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def collect():
    native = run_path(str(HERE / "acquire.py"))
    extras = run_path(str(HERE / "moved_acquire.py"))["EXTENSIONS"]
    templates = json.loads(decompress((HERE / "busy.json.gz").read_bytes()))
    entries = []
    for t in templates:
        depth = t["depth"]
        if depth > 2:
            continue
        n = t["level"]
        for seed in range(1478, 1494):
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
    # Targeted control after inspection. Change two remote initial hands.
    a, ids = native["setup"](2, False, "long", extras[2][:2], 1492)
    a.stock[ids[-1]] = 24001
    a.hand[ids[7]] = 1
    a.hand[ids[9]] = 0
    pair = native["measure"](a, ids, "long", False)
    assert pair == native["measure"](a, ids, "long", True)
    pair.update(first=a.hand[ids].tolist(), level=2, priority=False, depth=2)
    return json.dumps(pair, sort_keys=True, separators=(",", ":")).encode(), json.dumps(
        entries, separators=(",", ":"), sort_keys=True
    ).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--pair"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    pair, raw = collect()
    path = HERE / "pair.json.gz"
    if sys.argv[1:] == ["--pair"]:
        with path.open("xb") as out:
            out.write(compress(pair, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == pair
    path = HERE / "balance.json.gz"
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("All 128 fresh books match.")
