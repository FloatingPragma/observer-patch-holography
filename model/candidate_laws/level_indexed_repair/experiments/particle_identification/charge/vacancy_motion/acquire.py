"""Follow a prepared vacancy through common pulses from three independent donors."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ring_lab = runpy.run_path(str(HERE.parents[1] / "joint/pair_line/ring/acquire.py"))
lab = ring_lab["lab"]
sphere, counts, delta = (lab[k] for k in ("sphere", "counts", "delta"))
RING, RIM = ring_lab["RING"], ring_lab["RIM"]
A, B, C = RING[::2]
D, SPECTATOR = RIM[5], RIM[1]
DONORS = RIM[::2]
WITNESSES = (*RING, D, SPECTATOR)
NEXT = dict(zip((*RING, *DONORS), (*RING[1:], D, A, B, C), strict=True))


def exposure(bare, ids, mode, missing):
    stock = np.zeros_like(bare.a.stock)
    stock[bare.a.active] = 1
    hand = np.zeros_like(bare.a.hand)
    for u, v in NEXT.items():
        hand[ids[u]] = sphere.chart(u).index(v)
    holes = {C, D}
    if mode != "prefill":
        holes.add(B)
    if missing:
        holes.add(A)
    elif mode == "balanced":
        holes.add(SPECTATOR)
    for u in holes:
        stock[ids[u]] = 0
    bank = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert bank.settled and not counts(bank).any()

    def panel():
        return [lab["challenge"](bank, ids, u) for u in WITNESSES]

    phases = []
    opening = panel()
    for donor in DONORS:
        if mode == "prefill" and donor != DONORS[0]:
            break
        grant = [] if mode == "omit" and donor == DONORS[1] else [ids[donor]]
        bank = sphere.reserve(bank, grant)
        sphere.advance_reserved(bank, grant, limit=0)
        cuts = []
        while not bank.settled:
            before = counts(bank)
            bank.advance(limit=1)
            if frame := delta(bank, before):
                cuts.append(dict(frame=frame, prices=panel()))
        phases.append(dict(donor=donor if grant else None, cuts=cuts, prices=panel()))
    return dict(holes=sorted(holes), opening=opening, phases=phases)


def run(width):
    # The archived ring roster was physically checked at each working contact.
    with gzip.open(ring_lab["PRIOR"] / "books.json.gz") as f:
        reporters = json.load(f)["reporters"]
    result = {}
    for priority in (0, 1):
        bank, ids, _ = lab["apparatus"](width, priority, False, reporters)
        for mode in ("regular", "balanced", "omit", "prefill"):
            result[f"{priority}/{mode}"] = [
                exposure(bank, ids, mode, missing) for missing in (False, True)
            ]
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 16 native preparations and price challenges agree on collars 5 and 9.")
