"""Apply a common absolute work threshold after the actual signed returns."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = runpy.run_path(str(HERE.parent / "common/acquire.py"))
LAB, S, CHALLENGE = (COMMON[k] for k in ("LAB", "S", "CHALLENGE"))
RING, RIM = COMMON["RING"], COMMON["RIM"]


def acquire(width, paired=False):
    mesh, ids, stock = LAB["apparatus"](width)
    rim = [ids[u] for u in RIM]
    cases = {}
    for mount, sources in (("return", (0, 3)), ("turn2", (0,)), ("turn5", (3,))):
        if paired and mount != "return":
            continue
        for side in range(3):
            hands = np.zeros_like(mesh.hand)
            for i, u in enumerate(RING):
                aim = (
                    RIM[i]
                    if mount == f"turn{i}"
                    else RING[(i + (1 if i % 3 < 2 else -1)) % 6]
                )
                hands[ids[u]] = S.chart(u).index(aim)
            hands[rim] = side
            cold = S.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
            assert cold.settled and not CHALLENGE["counts"](cold).any()
            menus = (
                [("pair", sources)]
                if paired
                else [("blank", ()), *((str(s), (s,)) for s in sources)]
            )
            for name, preparation in menus:
                grants = [ids[RING[s]] for s in preparation]
                bank = S.reserve(cold, grants)
                S.advance_reserved(bank, grants)
                assert bank.settled
                science = CHALLENGE["delta"](bank, CHALLENGE["counts"](cold))
                readings = []
                for order in (range(6), reversed(range(6))):
                    panel = S.reserve(bank, rim)
                    S.advance_reserved(panel, rim, limit=0)
                    result = {}
                    for j in order:
                        before = CHALLENGE["counts"](panel)
                        status = int(CHALLENGE["mounted"](panel, [rim[j]]))
                        result[RIM[j]] = [status, CHALLENGE["delta"](panel, before)]
                    readings.append(result)
                assert readings[0] == readings[1]
                cases[f"{mount}/{name}/{side}"] = dict(
                    science=science, panel=readings[0]
                )
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for paired in (False, True):
        a = acquire(3, paired)
        assert a == acquire(6, paired)
        raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
        p = HERE / ("pair.json.gz" if paired else "books.json.gz")
        if "--record" in sys.argv and not p.exists():
            with p.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(p.read_bytes()) == raw
    print(
        "21 single-arm and blank panels plus 3 paired panels matched in both orders and on both collars."
    )
