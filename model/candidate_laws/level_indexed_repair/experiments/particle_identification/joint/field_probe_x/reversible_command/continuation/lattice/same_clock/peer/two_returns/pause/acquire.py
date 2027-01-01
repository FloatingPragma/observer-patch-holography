"""Repeated grants on the two return branches. Source code for the native comparison."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "acquire.py"))
F = APP["F"]
C = APP["C"]


def release(a, ids, sites, k, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = C["reserve"](F["Settlement"](opening), {ids[f]: 2 * k})
    hmark = 3 + list(a.priority[ids[p]]).index(ids[h])
    last = 0
    for t in range(2, 2 + 3 * k, 3):
        # The limit locates the complete intake of this specific receipt.
        b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(hmark) == t
        C["advance_reserved"](b, {ids[f]: 2}, limit=0)
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for var, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, target)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    return {"words": words, "loss": loss}, chart


def acquire(counts):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        lab = {"sites": sites, "chart": {}, "runs": {}}
        for k in counts:
            for reverse in (False, True):
                run, chart = release(a, lookup, sites, k, reverse)
                for key, value in chart.items():
                    assert lab["chart"].setdefault(key, value) == value
                assert lab["runs"].setdefault(k, run) == run
            print(sites[0], k, len(run["words"]), flush=True)
        data.append(lab)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for name, counts in [("pulses", range(1, 8)), ("eighth", [8])]:
        raw = json.dumps(
            acquire(counts), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
