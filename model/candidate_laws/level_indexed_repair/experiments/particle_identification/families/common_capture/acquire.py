"""Hold a common positive capture and ask for an outward or returning work report."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
LAB = runpy.run_path(str(PI / "joint/exit_charge/acquire.py"))
PRICE = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))
R, V, S = LAB["RING"], LAB["RIM"], LAB["sphere"]
T = V[1]


def run(width):
    mesh, ids, stock = LAB["apparatus"](width)
    remote = S.chart(T)[(S.chart(T).index(R[1]) + 1) % 3]
    sites = (R[0], R[1], R[2], T, remote)
    roster = {}
    groups = {}

    def enroll(words):
        for k in words:
            u = int(k)
            i = ids[u]
            outgoing = list(S.chart(u))
            incoming = [
                2 * int(mesh.names[int(j) // 2]) + int(j) % 2
                for j in mesh.priority[i]
                if j >= 0
            ]
            assert set(incoming) == {v for v in outgoing if not S.drain(v // 2)}
            assert roster.setdefault(u, [outgoing, incoming]) == [outgoing, incoming]

    def pulse(bank, donors):
        before = PRICE["counts"](bank)
        g = [ids[u] for u in donors]
        out = S.reserve(bank, g)
        S.advance_reserved(out, g)
        assert out.settled
        words = PRICE["delta"](out, before)
        enroll(words)
        return out, words

    def panel(bank):
        result = PRICE["prices"](bank, ids, sites)
        for row in result.values():
            enroll(row["words"])
        return result

    prefix = (
        S.chart(R[0]).index(R[1]),
        S.chart(R[1]).index(T),
        S.chart(R[2]).index(R[1]),
    )
    assert prefix == (0, 1, 2)
    for tail in product(range(3), repeat=3):
        opening = prefix + tail
        for mode, target in (("out", remote), ("back", R[1])):
            rows = {}
            for source in range(3):
                live = None
                for preset in (False, True):
                    hand = np.zeros_like(mesh.hand)
                    hand[[ids[u] for u in R]] = opening
                    if preset and source != 1:
                        i = ids[R[source]]
                        hand[i] = (hand[i] + 1) % 3
                    hand[ids[T]] = S.chart(T).index(target)
                    cold = S.Settlement(
                        replace(
                            mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask)
                        )
                    ).advance()
                    assert cold.settled and not PRICE["counts"](cold).any()
                    parked, blank = pulse(cold, [T])
                    assert blank == {}
                    after, capture = pulse(cold, [R[1 if preset else source]])
                    if not preset:
                        live = after
                    else:
                        assert all(
                            np.array_equal(getattr(after, k), getattr(live, k))
                            for k in ("stock", "hand", "mask")
                        )
                    end, report = pulse(after, [T])
                    row = {"capture": capture, "report": report, "blank": blank}
                    if tail in ((0, 0, 0), (0, 0, 1)):
                        row["prices"] = [panel(x) for x in (cold, after, parked, end)]
                    rows[f"{source}/{int(preset)}"] = row
            groups["".join(map(str, opening)) + "/" + mode] = rows
    return dict(ring=R, rim=V, target=remote, roster=roster, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    a = run(3)
    assert a == run(6)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if "--record" in sys.argv and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "324 funded source and preset arms, each with a blank, match on both physical collars."
    )
