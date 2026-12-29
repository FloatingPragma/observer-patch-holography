"""Challenge the measured source and the first differing door on the same echo."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARKERS = HERE.parent / "marker_flights"
LAB = run_path(str(MARKERS / "acquire.py"))
continued = run_path(str(MARKERS / "vacancy/check.py"))["continue_copy"]


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import reserve

    outer = rig["groups"][-1]
    a, b, c = rig["homes"]
    w = next(h for h in outer if str(h).endswith("788144"))
    loc = rig["loc"]
    roster, collectors = {}, set()
    probe = LAB["instrument"](rig, roster, collectors)
    rows = {}
    for arm in ("0", "01", "02"):
        bank, _ = rig["source_bank"](rig["sources"][arm])
        for _ in range(4):
            for h in outer:
                bank = rig["fund"](bank, [h])
        for _ in range(15):
            bank = rig["fund"](bank, [w])
        _, test = probe(bank, 27, 1, {})
        original = reserve(bank, [])
        if arm == "0":
            altered = rig["fund"](bank, [36])
        else:
            altered = reserve(bank, [])
            assert altered.stock[loc(36)] == 1
            altered.stock[loc(36)] -= 1
            altered.stock[altered.a.sink] += 1
        results = {}
        for opening, state in (("original", original), ("altered", altered)):
            attempts = {}
            for mode, labels in (
                ("plain", {}),
                ("tag", {w: 16, b: 2, c: 4, 36: 8}),
                ("swap", {w: 16, b: 4, c: 2, 36: 8}),
            ):
                attempts[mode] = continued(state, loc, w, labels)
            for u in attempts["plain"]["words"]:
                roster[u] = LAB["RIG"]["RIG"]["roster"](rig["mesh"], int(u))
            results[opening] = attempts
        rows[arm] = dict(door=test, trials=results, clock=int(bank.credit[loc(w)]))
    return dict(
        rows=rows, w=w, source=[a, b, c], roster=roster, collectors=sorted(collectors)
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    result = acquire(14)
    assert result == acquire(18)
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "landmarks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as handle:
            handle.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Three openings, with work at home 36 challenged on both collars and marks exchanged."
    )
