"""Reacquire the three held emitter openings with all native task challenges."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, S, PROBE, RING, RIM = (PAIR[k] for k in ("LAB", "S", "PROBE", "RING", "RIM"))


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    original = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        v = RIM[i] if i in (1, 4) else RING[(i + (1 if i in (0, 3) else -1)) % 6]
        original[ids[u]] = S.chart(u).index(v)
    source = RING[2]
    groups = []
    for reversed_order in (False, True):
        order = mesh.priority
        if reversed_order:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        roster, cases = {}, {}
        for side in range(3):
            hand = original.copy()
            hand[ids[source]] = side
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=order)
            ).advance()
            assert cold.settled and not PAIR["NATIVE"]["counts"](cold).any()
            for count in range(3):
                cases[f"{side}/{count}"] = PROBE["record"](
                    cold, ids, RING + RIM, roster, [source] * count
                )
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All 18 native releases and controls agree on collars three and six.")
