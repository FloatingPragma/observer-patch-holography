"""Place the common three-door motor at each previously identified natural release."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = (
    HERE.parents[3] / "particle_identification/energy/rest_pair/optical_x/common_radar"
)
LAB = run_path(str(COMMON / "acquire.py"))
OPEN = LAB["OPENINGS"]
MOTION = run_path(str(HERE.parent / "read.py"))


def through_clearance(case):
    """Continue the unchanged motor protocol past a natural return until no work remains."""
    bank = LAB["fork"](case["bank"])
    ids = case["ids"]
    names = {i: name for name, i in ids.items()}
    motor = ids[case["motor"]]
    taps = list(map(int, bank.near[motor]))
    bank.stock[motor] += LAB["POWER"] + 1 - int(bank.stock[motor])
    fields = LAB["View"](*(getattr(bank, k).ctypes.data for k in LAB["FIELDS"]))
    total = int(bank.stock.sum())
    cut = bank.credit + bank.debit
    turns, retired = [], []
    for _ in range(LAB["HALVES"]):
        previous = int(bank.debit[motor])
        error = LAB["native"]().advance(
            ctypes.byref(fields), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        )
        if error:
            raise RuntimeError(f"Native service returned {error}")
        spent = int(bank.debit[motor]) - previous
        if spent:
            assert spent == 3
            turns.append(int(bank.debit[motor] - case["bank"].debit[motor]))
            for tap in taps:
                retired.append(
                    [
                        names[tap],
                        int(bank.credit[tap]),
                        int(bank.debit[tap]),
                        int(bank.stock[tap]),
                        int(bank.stock[bank.a.sink]),
                    ]
                )
                bank.stock[tap] -= 1
                bank.stock[bank.a.sink] += 1
        assert int(bank.stock.sum()) == total and bank.stock.min() >= 0
        if bank.settled:
            break
    assert bank.settled and len(turns) == LAB["POWER"] // 3
    changed = np.flatnonzero(bank.credit + bank.debit != cut)
    return {
        "pages": {
            str(names[i]): bank.words(i)[cut[i] :].tobytes().hex() for i in changed
        },
        "doors": {
            str(names[i]): [names.get(int(j)) for j in bank.near[i]] for i in changed
        },
        "priority": {
            str(names[i]): [names.get(int(j)) for j in bank.priority[i]]
            for i in changed
        },
        "origin": {
            str(names[i]): [int(case["bank"].credit[i]), int(case["bank"].debit[i])]
            for i in changed
        },
        "power": LAB["POWER"],
        "retired": retired,
        "turns": turns,
        "settled": bank.settled,
    }


def campaign(width):
    panel = OPEN["gravity_books"]()[str(width)]
    names = panel["arms"]["C3"]["shots"]
    (large,) = [int(h) for h in names if int(h) % 1_000_000 == 788043]
    result = {}
    for arm in ("blank", "C3", "direct"):
        with OPEN["preparation_imports"]():
            quiet, ids, *_ = OPEN["gravity"](arm, width)
            from continuation import advance_reserved, reserve
        result[arm] = {}
        for h in (large, 12):
            visited = set()
            for c in MOTION["ARMS"]:
                record = panel["arms"][c]["shots"][str(h)]
                visited.update(
                    MOTION["flight"](
                        h, record["words"], panel["roster"], record["loss"]
                    )
                )
            (motor,) = set(panel["roster"][str(h)]["doors"]) - visited
            path = MOTION["flight"](
                h, panel["arms"][arm]["shots"][str(h)]["words"], panel["roster"]
            )
            start = reserve(quiet, [ids[h]])
            advance_reserved(start, [ids[h]], limit=0)
            case = {"ids": ids, "bank": start, "sites": path[:3], "motor": motor}
            shots = {
                key: LAB["shot"](case, 0, mode=mode, priority=priority)
                for key, mode, priority in (
                    ("natural", "powered", "native"),
                    ("off", "undriven", "native"),
                    ("motor_only", "motor-only", "native"),
                    ("first", "powered", "first"),
                    ("last", "powered", "last"),
                )
            }
            result[arm][str(h)] = {
                "motor": motor,
                "shots": shots,
                "cleared": through_clearance(case),
            }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    narrow, wide = (campaign(w) for w in (14, 18))
    assert narrow == wide
    raw = json.dumps(wide, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("The two collar widths returned identical records.")
