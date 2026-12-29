"""Record the released return and tip-diversion comparison on the original ring."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parent / "acquire.py"))
RING, RIM, S = (PRIOR[k] for k in ("RING", "RIM", "sphere"))


def acquire(width):
    mesh, ids, stock = PRIOR["apparatus"](width)
    cases, roster = {}, {}
    for setting, sources in (("return", (0, 3)), ("turn2", (0,)), ("turn5", (3,))):
        hand = np.zeros_like(mesh.hand)
        for i, u in enumerate(RING):
            goal = RING[(i + (1 if i % 3 < 2 else -1)) % 6]
            if setting == f"turn{i}":
                goal = RIM[i]
            hand[ids[u]] = S.chart(u).index(goal)
        cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        for grants in ([], *([RING[j]] for j in sources)):
            arm = "blank" if not grants else str(RING.index(grants[0]))
            cases[f"{setting}/{arm}"] = PRIOR["PROBE"]["record"](
                cold, ids, (*RING, *RIM), roster, grants
            )
    return dict(ring=RING, rim=RIM, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both one-grant returns, both single-door diversions and all three blanks match on collars 3 and 6.")
