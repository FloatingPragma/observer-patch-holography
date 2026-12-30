"""Native two-unit trials with local price probes on separate copies."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
g = run_path(str(HERE / "pair_guides.py"))
common = run_path(str(HERE / "acquire.py"))
physical = common["physical"]
from acquire import Q  # noqa: E402


def probes(cold, ids, core, arc, roster, grants, relay):
    from acquire import measure

    w, _, b, c, *_ = core
    base, first = measure(cold, ids, grants, roster)
    if relay:
        reply = measure(base, ids, [b], roster)[1]["books"]
        return dict(first=first["books"], reply=reply)
    single = {u: measure(base, ids, [u], roster)[1]["books"]
              for u in core + arc if u not in (w, c)}
    double = measure(base, ids, [b, b], roster)[1]["books"]
    return dict(first=first["books"], single=single, double=double)


def returned(base, ids, core, layout, priority, roster):
    arms, path, m, x = layout
    w, a, b, c, i, j, k, t, d, f = core
    aims = dict(zip(core, (a, w, i, w, j, k, a, d, f, c), strict=True))
    aims.update(arms)
    hand = base.hand.copy()
    for u, v in aims.items():
        hand[ids[u]] = physical.chart(u).index(v)
        assert base.near[ids[u], hand[ids[u]]] == ids[v]
    shots = {}
    for key, missing in (("ready", {x, c}), ("empty", {x, c, m})):
        stock = np.zeros_like(base.stock)
        for u in aims.keys() - missing:
            stock[ids[u]] = 1
        cold = physical.Settlement(
            replace(base, hand=hand, stock=stock, priority=priority)
        ).advance()
        assert cold.settled and not cold.credit.any()
        shots[key] = {name: probes(cold, ids, core, path, roster, grants, True)
                      for name, grants in (("split", [w, c]), ("neutral", [c, c]))}
    return shots


def sample(width, mode):
    relay = mode == "relay"
    data = {"rosters": [{}, {}], "trials": {}}
    for core, arc in g["guides"](Q):
        w, a, b, c, i, j, k, t, d, f = core
        cover = set(core + arc)
        o = g["after"](b, i)
        if relay:
            if o in cover:
                continue
            cover.add(o)
        if mode == "mirror":
            layout = g["mirrors"](core)
            if layout is None:
                continue
            cover.update(layout[0])
            cover.update(layout[1])
        for _ in range(width):
            cover.update({v for u in cover for v in physical.chart(u)})
        base = physical.native_map(cover)
        ids = {2 * h + lane: 2 * n + lane for n, h in enumerate(base.names)
               for lane in (0, 1)}
        assert len(arc) == 12
        for rev, roster in enumerate(data["rosters"]):
            priority = base.priority.copy() if rev else np.sort(base.near, axis=1)
            priority[priority == base.sink] = -1
            if mode == "mirror":
                data["trials"][f"{w}/{rev}"] = returned(base, ids, core, layout, priority, roster)
                continue
            for mid in (5, 6):
                hand = base.hand.copy()
                aims = dict(zip(core, (a, w, i, w, j, k, a, d, f, c), strict=True))
                for n, u in enumerate(arc):
                    if n != mid:
                        aims[u] = arc[n + 1 if n < mid else n - 1]
                if relay:
                    aims[o] = b
                for u, v in aims.items():
                    hand[ids[u]] = physical.chart(u).index(v)
                    assert base.near[ids[u], hand[ids[u]]] == ids[v]
                settings = data["trials"][f"{w}/{rev}/{mid}"] = {}
                for name, grants in {
                    "blank": [], "one": [w], "pair": [w, w],
                    "split": [w, c], "neutral": [c, c], "gap": [w, w],
                }.items():
                    if mode != "pair" and name not in ("pair", "split", "neutral"):
                        continue
                    stock = np.zeros_like(base.stock)
                    for u in aims:
                        if u != c and not (name == "gap" and u == j):
                            stock[ids[u]] = 1
                    cold = physical.Settlement(
                        replace(base, hand=hand, stock=stock, priority=priority)
                    ).advance()
                    assert cold.settled and not cold.credit.any()
                    if mode != "pair":
                        settings[name] = probes(cold, ids, core, arc, roster, grants, relay)
                    else:
                        settings[name] = common["record"](cold, ids, (w, c, a, t), roster, grants)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both collars.")
    for mode in ("mirror", "relay", "pair", "probe"):
        path = HERE / f"{mode}.json.gz"
        raw = sample(4, mode)
        print(path.name, sha256(raw).hexdigest(), flush=True)
        assert sample(7, mode) == raw
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
