"""Three quiet stations buy one marked contact each after the branches clear."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE / "acquire.py"))
S, LAB, NATIVE, RING, RIM = (OLD[k] for k in ("S", "LAB", "NATIVE", "RING", "RIM"))
SOURCE = RING[2]
PROBES = [RING[5], 33363971, RING[0]]
TARGETS = [RING[4], RIM[2], RING[1]]
MARKERS = [RIM[4], 33363973, RIM[1]]


def acquisition(width):
    mesh, ids, stock = LAB["apparatus"](width)
    groups = []
    for reverse in (False, True):
        order = mesh.priority
        if reverse:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        cases, roster = {}, {}
        for first in range(3):
            hand = np.zeros_like(mesh.hand)
            for i, u in enumerate(RING):
                v = (
                    RIM[i]
                    if i in (1, 4)
                    else RING[(i + (1 if i in (0, 3) else -1)) % 6]
                )
                hand[ids[u]] = S.chart(u).index(v)
            hand[ids[SOURCE]] = first
            for donors in (PROBES, MARKERS):
                for u, v in zip(donors, TARGETS, strict=True):
                    hand[ids[u]] = S.chart(u).index(v)
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=order)
            ).advance()
            assert cold.settled and not NATIVE["counts"](cold).any()

            def ledger(bank, start):
                books = NATIVE["delta"](bank, start)
                for key in books:
                    u = int(key)
                    local = ids[u]
                    doors = S.chart(u)
                    payers = sorted(
                        (v for v in doors if not S.drain(v // 2)), reverse=not reverse
                    )
                    assert list(bank.priority[local, : len(payers)]) == [
                        ids[v] for v in payers
                    ]
                    assert all(
                        bank.near[local, k] == ids[v] for k, v in enumerate(doors)
                    )
                    assert roster.setdefault(key, [doors, payers]) == [doors, payers]
                return books

            def single(bank, station):
                before = NATIVE["counts"](bank)
                assert NATIVE["mounted"](bank, [ids[station]]) == 0
                return ledger(bank, before)

            for count in range(4):
                funded = [ids[SOURCE]] * count
                reference = S.reserve(cold, funded)
                S.advance_reserved(reference, funded)
                assert reference.settled
                genuine = ledger(reference, NATIVE["counts"](cold))
                active = [(first + j) % 3 for j in range(count)]
                for fake in (False, True):
                    prep = (
                        [ids[MARKERS[i]] for i in active for _ in range(2)]
                        if fake
                        else []
                    )
                    bank = S.reserve(
                        cold if fake else reference,
                        prep + [ids[v] for v in PROBES] + [ids[PROBES[1]]],
                    )
                    S.advance_reserved(bank, prep, limit=0)
                    markers = [single(bank, MARKERS[i]) for i in active] if fake else []
                    # The monitors are quiet throughout preparation. On marked controls
                    # hold the three targets until after their readings.
                    funds = [ids[v] for v in PROBES] + [ids[PROBES[1]]]
                    S.advance_reserved(bank, funds, limit=0)
                    probes = [single(bank, u) for u in PROBES]
                    cases[f"{first}/{count}/{int(fake)}"] = dict(
                        science={} if fake else genuine,
                        grants=[MARKERS[i] for i in active for _ in range(2)]
                        if fake
                        else [SOURCE] * count,
                        marks=markers,
                        probes=probes,
                        dates=[
                            [int(bank.credit[ids[u]]), int(bank.debit[ids[u]])]
                            for u in PROBES + TARGETS
                        ],
                    )
        groups.append(dict(roster=roster, cases=cases))
    return dict(probes=PROBES, targets=TARGETS, markers=MARKERS, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = acquisition(3)
    assert rows == acquisition(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "survey.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Three paid probes on all 48 genuine and marked preparations match on both collars."
    )
