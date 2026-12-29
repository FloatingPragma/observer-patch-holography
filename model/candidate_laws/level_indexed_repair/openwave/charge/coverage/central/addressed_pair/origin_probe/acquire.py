"""Probe a fixed catcher after exchanging the origins of two separated deposits."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
S, SERVICE, MOUNT, RING, RIM = (LAB[k] for k in ("S", "NATIVE", "LAB", "RING", "RIM"))
SOURCE = RING[2]
CHILD = (RING[1], RING[3])
CATCH = (RIM[1], RIM[2])
CALL = (33358338, 33363971)
CLOSER = 32670723
OPENING = (0, 0, 2, 2, 0, 0)


def operate(mesh, ids, stock, initial, arm, tags, target):
    real = arm in ("AB", "BA")
    birth = [SOURCE, SOURCE] if real else list(CATCH)
    labels = mesh.mask.copy()
    assert not any(labels[ids[u]] for u in (*RING, *RIM, *CALL, CLOSER))
    bits = {"clear": (0, 0), "marked": (1, 2), "swapped": (2, 1)}[tags]
    if real:
        for u, bit in zip(CHILD, bits, strict=True):
            labels[ids[u]] = bit
    else:
        # Mount at the two empty catchers exactly the reporter bits predicted
        # after the real science exposure; no emitter or guide is activated.
        labels[ids[CATCH[0]]] = bits[0] | bits[1]
        labels[ids[CATCH[1]]] = bits[0 if arm.endswith("AB") else 1]
    cold = S.Settlement(replace(mesh, stock=stock, hand=initial, mask=labels)).advance()
    assert cold.settled and not SERVICE["counts"](cold).any()
    budget = Counter(ids[u] for u in [*birth, CALL[target], CLOSER])
    bank = S.reserve(cold, budget)
    records = []

    def grant(funds):
        S.advance_reserved(bank, [ids[u] for u in funds], limit=0)

    def pay(u):
        old = SERVICE["counts"](bank)
        assert SERVICE["mounted"](bank, [ids[u]]) == 0
        words = SERVICE["delta"](bank, old)
        issue = bytes.fromhex(words[str(u)])
        assert len(issue) == 1 and (issue[0] & 7) < 3
        records.append(words)
        return S.chart(u)[issue[0] & 7]

    def holdings():
        return [int(bank.stock[ids[u]]) for u in (*RING, *RIM)]

    grant(birth)
    if real:
        assert [pay(SOURCE), pay(SOURCE)] == list(CHILD)
        after_birth = holdings()
        order = (0, 1) if arm == "AB" else (1, 0)
        positions = list(CHILD)
        for i in order:
            while positions[i] in RING:
                positions[i] = pay(positions[i])
                assert positions[i] != positions[1 - i]
    else:
        after_birth = holdings()
    start = len(records)
    assert holdings() == [1] * 6 + [int(u in CATCH) for u in RIM]
    before = [int(bank.credit[ids[u]]) for u in (*CALL, *CATCH, RIM[0], SOURCE)]
    grant([CALL[target]])
    assert pay(CALL[target]) == CATCH[target]
    v = pay(CATCH[target])
    while v in RING:
        v = pay(v)
    assert v in RIM
    grant([CLOSER])
    assert pay(CLOSER) == RIM[0]
    assert not bank.remaining and not bank.stock[mesh.sink]
    return dict(
        birth=birth,
        holdingsAfterBirth=after_birth,
        start=start,
        credits=before,
        words=records,
    )


def acquire(width):
    mesh, ids, stock = MOUNT["apparatus"](width)
    initial = np.zeros_like(mesh.hand)
    for u, k in zip(RING, OPENING, strict=True):
        initial[ids[u]] = k
    for k, c in zip((1, 2), CATCH, strict=True):
        initial[ids[c]] = S.chart(c).index(RING[k])
    for u, v in zip([*CALL, CLOSER], [*CATCH, RIM[0]], strict=True):
        stock[ids[u]] = 1
        initial[ids[u]] = S.chart(u).index(v)
    chart = {str(u): list(S.chart(u)) for u in (*RING, *RIM, *CALL, CLOSER)}
    for u, vs in chart.items():
        assert all(
            not S.drain(v // 2) and mesh.near[ids[int(u)], k] == ids[v]
            for k, v in enumerate(vs)
        )
    trials = {}
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        base = replace(mesh, priority=priority)
        for arm in ("AB", "BA", "directAB", "directBA"):
            for tags in ("clear", "marked", "swapped"):
                for target in range(2):
                    key = f"{int(reverse)}/{arm}/{tags}/{target}"
                    trials[key] = operate(base, ids, stock, initial, arm, tags, target)
    return dict(chart=chart, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 48 two-branch histories and probes match on both physical collars.")
