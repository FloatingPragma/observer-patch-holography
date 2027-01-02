"""Mount two native mark readers per replica, keeping all payment words fixed."""

import argparse
from dataclasses import replace
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
B = run_path(str(HERE / "books.py"))
PAIRS = ((0, 6, 3), (0, 6, 21), (2, 22, 35), (6, 12, 3), (6, 12, 15))


def record(d, even, odd, reverse, a=None):
    if a is None:
        a = LAB["prepare"](**d["options"])
        a.stock[:len(d["tape"]):2] += d["extra"]
    # The same home permutation as paired_ticks.acquire.registration,
    # using the complete address table of the opening.
    f = np.arange(a.sink+1, dtype=np.int32)
    f[[0, 1, even, even+1]] = [even, even+1, 0, 1]
    names = a.names.copy()
    names[0], names[even//2] = names[even//2], names[0]
    p = a.priority[f]
    b = replace(a, names=names, near=f[a.near[f]], priority=np.where(p < 0, -1, f[p]),
                stock=a.stock[f], mask=a.mask[f], hand=a.hand[f], active=a.active[f],
                sources=f[a.sources].tolist(), bea=int(f[odd]))
    run = LAB["Settlement"](b).advance(reverse=reverse)
    assert run.settled and f[even] == 0
    for u, w in enumerate(d["tape"]):
        assert a.address(u) == b.address(f[u])
        assert run.words(f[u]).tobytes().hex() == w
    reports = [[entry["latestForeignCredit"] for entry in run.journal(f[u])
                if entry["kind"] == "credit"] for u in (even, odd)]
    return dict(seed=d["options"]["seed"], readers=[even, odd],
                reports=reports, digest=run.fingerprint())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    parser.add_argument("--nested", action="store_true", help="register the Level 1 pairs")
    args = parser.parse_args()
    cases = B["load"]()
    readings = []
    pairs = ((8, 66, 73), (9, 66, 73), (10, 138, 109), (11, 138, 109)) if args.nested else PAIRS
    for index, even, odd in pairs:
        result = record(cases[index], even, odd, False)
        assert result == record(cases[index], even, odd, True)
        readings.append(result)
    raw = json.dumps(readings, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("nested.json.xz" if args.nested else "marks.json.xz")
    if args.record and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw))
    assert raw == lzma.decompress(file.read_bytes())
    print(sha256(raw).hexdigest(), file.stat().st_size)
