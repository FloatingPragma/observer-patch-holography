"""Retain the first B receipt, then release or physically signal A."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "acquire.py"))
S, LAB, PROBE, RING, RIM = (PARENT[k] for k in ("S", "LAB", "PROBE", "RING", "RIM"))
NATIVE = PARENT["TRI"]["PAIR"]["NATIVE"]
SITES = RING + RIM
A, B, C = RING[3], RING[4], RIM[4]


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    groups = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        cases, roster = {}, {}
        for mode in ("direct", "relay"):
            hands = np.zeros_like(mesh.hand)
            hands[[ids[v] for v in RING]] = PARENT["HANDS"]
            if mode == "relay":
                hands[ids[C]] = S.chart(C).index(B)
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hands, priority=priority)
            ).advance()
            captured = None
            for when in (
                ("early", "late")
                if mode == "direct"
                else ("early", "late", "free", "off")
            ):
                grants = [A, A] if mode == "direct" else [C, A]
                if when != "off":
                    grants += [B, B]
                bank = S.reserve(cold, [ids[v] for v in grants])
                events = []

                def panel():
                    return PROBE["prices"](bank, ids, SITES, roster, through_cost=True)

                def fund(*stations):
                    S.advance_reserved(bank, [ids[v] for v in stations], limit=0)
                    events.append({"fund": stations, "panel": panel()})

                def service():
                    while not bank.settled:
                        old = NATIVE["counts"](bank)
                        bank.advance(limit=1)
                        entries = NATIVE["delta"](bank, old)
                        if entries:
                            events.append({"words": entries, "panel": panel()})
                            return True
                    return False

                def settle():
                    while service():
                        pass

                def permit(station):
                    old = NATIVE["counts"](bank)
                    code = NATIVE["mounted"](bank, [ids[station]])
                    assert code in (0, 8)
                    events.append(
                        {
                            "permit": station,
                            "code": code,
                            "words": NATIVE["delta"](bank, old),
                            "panel": panel(),
                        }
                    )

                if when in ("early", "off"):
                    initial = panel()
                if when == "early":
                    fund(B, B)
                    assert service() and bank.credit[ids[C]] == 1
                    captured = bank, initial, events.copy()
                if when != "off":
                    # The same retained receiver and companion, including every
                    # prior payment, grant and unspent reservation, on both arms.
                    witness, initial, prefix = captured
                    bank, events = S.reserve(witness, []), prefix.copy()
                if when == "late":
                    settle()
                if mode == "direct":
                    fund(A, A)
                else:
                    fund(C)
                    if when == "free":
                        assert service() and bank.credit[ids[B]] == 1
                        assert service() and bank.credit[ids[A]] == 1
                    else:
                        permit(C)
                        permit(B)
                    fund(A)
                settle()
                assert not any(bank.remaining.values()) and Counter(grants) == Counter(
                    u for event in events for u in event.get("fund", ())
                )
                cases[f"{mode}/{when}"] = dict(cold=initial, events=events)
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "All six continuing preparations reproduce on each receiving priority and both collars."
    )
