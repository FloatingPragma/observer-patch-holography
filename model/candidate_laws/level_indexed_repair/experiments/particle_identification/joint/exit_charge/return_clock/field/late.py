"""Acquire a field choice after the middle station has received the signed work."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE / "acquire.py"))
LAB, S, RING, RIM, PROBE, PHYSICAL = (
    FIELD[k] for k in ("LAB", "S", "RING", "RIM", "PROBE", "PHYSICAL")
)


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    endpoints = [RING[i] for i in (1, 2, 4, 5)]
    stock[[ids[u] for u in endpoints]] = 0
    groups = []
    for priority in (0, 1):
        order = mesh.priority if not priority else np.sort(mesh.near, axis=1)
        if priority:
            order[order == mesh.sink] = -1
        settings, roster = {}, {}

        def panel(bank):
            return PROBE["prices"](bank, ids, RING + RIM, roster, through_cost=True)

        for mode in ("00", "++", "--"):
            for preset in (False,) if mode == "00" else (False, True):
                hand = np.zeros_like(mesh.hand)
                for i, u in enumerate(RING):
                    hand[ids[u]] = S.chart(u).index(
                        RING[(i + (1 if i % 3 < 2 else -1)) % 6]
                    )
                active = (
                    []
                    if mode == "00"
                    else [endpoints[j] for j in ((0, 2) if mode == "++" else (1, 3))]
                )
                if preset:
                    for u in active:
                        hand[ids[u]] = (hand[ids[u]] + 1) % 3
                funds = (
                    endpoints
                    if preset or not active
                    else [v for v in active for _ in range(2)]
                )
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, priority=order)
                ).advance()
                assert cold.settled and not PHYSICAL["counts"](cold).any()
                setting = {}
                for label in ("blank", "0", "3"):
                    probe = [] if label == "blank" else [ids[RING[int(label)]]]
                    arrived = S.reserve(cold, probe)
                    S.advance_reserved(arrived, probe)
                    assert arrived.settled
                    incoming = PHYSICAL["delta"](arrived, PHYSICAL["counts"](cold))
                    start = PHYSICAL["counts"](arrived)
                    paid = [ids[u] for u in funds]
                    bank = S.reserve(arrived, paid)
                    S.advance_reserved(bank, paid, limit=0)
                    if active and not preset:
                        assert PHYSICAL["mounted"](bank, [ids[u] for u in active]) == 0
                    tickets = PHYSICAL["delta"](bank, start)
                    tail = PROBE["record"](bank, ids, RING + RIM, roster, [])
                    assert tail.pop("admission") == tail["cold"] and not tail.pop(
                        "grants"
                    )
                    setting[label] = dict(
                        early=incoming,
                        arrival=panel(arrived),
                        funds=funds,
                        field=tickets,
                        after=tail["cold"],
                        free=tail["cuts"],
                    )
                settings[f"{mode}/{'preset' if preset else 'live'}"] = setting
        groups.append(dict(settings=settings, roster=roster))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "late.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 30 delayed-choice comparisons reproduce on both native collars.")
