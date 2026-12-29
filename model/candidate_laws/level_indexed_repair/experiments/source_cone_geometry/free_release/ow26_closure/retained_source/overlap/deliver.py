"""Admit reporting work after the source measurement; let 0 receive the two replies."""

from hashlib import sha256
import ctypes as C
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE / "acquire.py"))
RIG = base["RIG"]


def route(a, b):
    queue = [a]
    parents = {a: None}
    for h in queue:
        if h == b:
            break
        for v in RIG["chart"](h):
            if v not in parents and RIG["working"](202, v // 2):
                queue.append(v)
                parents[v] = h
    path = []
    while b is not None:
        path.append(b)
        b = parents[b]
    return path[::-1]


def run(width):
    from continuation import reserve, advance_reserved
    from engine import FIELDS, View, native

    out = {}

    def collect(bits, before, after, groups, hubs, loc, words):
        key = "".join(map(str, bits))
        if key in out:
            return
        path = route(groups[0][0], groups[1][0])
        middle = path.index(0)
        routes = [path[: middle + 1], path[middle:][::-1]]
        (marker,) = [v for v in RIG["chart"](0) if v not in path]
        grants = [h for h in path if h != 0 for _ in range(7)] + [marker] * 4
        sites = [loc(h) for h in grants]
        coupons = []
        for head in (path[0], path[-1]):
            book = list(map(int, after.words(loc(head))))
            (one,) = [i for i, w in enumerate(book) if (w & 7) < 3]
            coupons.append(sum((w & 7) >= 3 for w in book[:one]))
        arms = {}
        for bad in (False, True):
            cp = reserve(after, sites)
            advance_reserved(cp, sites, limit=0)
            view = View(*(getattr(cp, k).ctypes.data for k in FIELDS))

            def tell(h, n):
                turns = np.array([loc(h)] * (3 * n), dtype=np.int32)
                assert (
                    native().mounted(
                        C.byref(view),
                        cp.a.sink,
                        cp.a.bea,
                        cp.front.shape[1],
                        turns.ctypes.data,
                        len(turns),
                    )
                    == 0
                )

            for j, (segment, payload) in enumerate(zip(routes, coupons)):
                for index, (h, v) in enumerate(zip(segment, segment[1:])):
                    record = len(cp.words(loc(v)))
                    code = (
                        1 if bad and j == 1 and index == len(segment) - 2 else payload
                    )
                    tell(h, code)
                    fresh = cp.words(loc(v))[record:]
                    payload = sum(
                        (w & 7) >= 3 and cp.priority[loc(v), (w & 7) - 3] == loc(h)
                        for w in fresh
                    )
                    assert payload == code
            tell(marker, 1)
            arms["clipped" if bad else "honest"] = words(cp, after)
        out[key] = dict(path=path, marker=marker, coupons=coupons, arms=arms)

    frame = base["run"](width, collect)
    return {"cases": out, "rosters": frame["rosters"]}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable checks.")
    assert (
        sha256((HERE / "DELIVERY.md").read_bytes()).hexdigest()
        == "3d3d948895d2c1c02a617768bddd62ea01a1e67d9629331cda4fef0d9bb66b02"
    )
    data = json.dumps(
        {str(w): run(w) for w in (1, 2)}, sort_keys=True, separators=(",", ":")
    ).encode()
    f = HERE / "delivery.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as t:
            t.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(f.read_bytes()) == data
    print(
        "Replayed two paid reports to 0 on all four sources and clipped controls on both collars."
    )
