"""Reverse a real local payment while the native donor release is held at receipt 2320."""

import argparse
from collections import Counter
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from engine import FIELDS, Settlement, View, native, totals  # noqa: E402
from opening import prepare  # noqa: E402

OLD = run_path(str(HERE.parent / "read.py"))
SERIAL = run_path(str(HERE.parent / "far_flight.py"))["LAB"]
TARGET, RELAY, FAR = 1574, 1573, 834


def trial(opening, route, original_words, setting, keep):
    # Ordinary issue counts for a larger stock bound the number of mounted
    # services with fewer grants and the same doors. Reserve first, then load
    # only the actual opening. Every trial has independent storage.
    reserve = opening.stock.copy()
    reserve[route[0]] += 1
    reserve[[TARGET, RELAY, FAR]] += 6
    bank = Settlement(replace(opening, stock=reserve))
    bank.stock[:] = opening.stock
    view = View(*(getattr(bank, field).ctypes.data for field in FIELDS))

    def run(actions):
        actions = np.asarray(actions, dtype=np.int32)
        return native().mounted(
            ctypes.byref(view),
            opening.sink,
            opening.bea,
            bank.front.shape[1],
            actions.ctypes.data,
            len(actions),
        )

    assert run([-route[0] - 1, 1, *route[:-1]]) == 0
    counts = Counter(route[:-1]) + Counter(route[1:])
    for u, n in counts.items():
        assert bank.words(u).tobytes() == bytes.fromhex(original_words[str(u)][3])[:n]
    assert bank.stock[TARGET] == 2 and bank.stock[RELAY] == bank.stock[FAR] == 1
    before = bank.credit + bank.debit
    if not keep:
        # On the control copy park just the received unit outside service.
        bank.stock[TARGET] -= 1
    actions = []

    def fund(u):
        assert run([-u - 1, 1]) == 0
        actions.append(["grant", u])

    def bid(u):
        code = run([u])
        assert code in (0, 8)
        if code == 8:
            actions.append(["refused", u])
            return False
        side = int(bank.words(u)[-1]) % 8
        v = int(bank.near[u, side])
        actions.append(["paid", u, v])
        return True

    # Aim 834 back at 1573 with two separately funded payments. Neither
    # touches 1574. The relay already faces 834 at the arrest.
    assert bank.near[RELAY, bank.hand[RELAY]] == FAR
    for _ in range(2):
        fund(FAR)
        assert bid(FAR) and actions[-1][-1] not in (RELAY, TARGET)
    assert bank.near[FAR, bank.hand[FAR]] == RELAY
    if setting == "idle":
        fund(RELAY)
        fund(FAR)
    else:
        payer, payee = (RELAY, FAR) if setting == "forward" else (FAR, RELAY)
        fund(payer)
        assert bid(payer) and actions[-1] == ["paid", payer, payee]
        fund(payer)
    assert bank.stock[RELAY] == bank.stock[FAR] == 2
    assert before[TARGET] == bank.credit[TARGET] + bank.debit[TARGET]
    assert bid(RELAY)
    for _ in range(3):
        if not bid(TARGET):
            fund(TARGET)
            assert bid(TARGET)
    after = bank.credit + bank.debit
    pages = {
        str(u): bank.words(u)[before[u] :].tobytes().hex()
        for u in np.flatnonzero(after != before)
    }
    return {"actions": actions, "pages": pages}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    source = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    series = json.loads(
        gzip.decompress((SERIAL["HERE"] / "flights.json.gz").read_bytes())
    )
    q = OLD["METER"]["weights"]()
    opening = prepare(5, placement=1, seed=87491, stock=4)
    stock, ready, paid = totals(opening)
    assert int(paid.sum()) == source["opening_issues"] == 83561081
    assert np.array_equal(ready, SERIAL["unpack"](series, "start", "<i"))
    opening = replace(
        opening, stock=stock, hand=ready, mask=opening.active.astype(np.uint8) * 31
    )
    output = {}
    for name in ("original", "opposite", "zero", "same"):
        arm = source["arms"][name]
        route, dates, *_ = OLD["flight"](arm, q)
        cut = next(
            i
            for i, u in enumerate(route)
            if i and u == TARGET and dates[i - 1][1] == 2320
        )
        result = {
            mode: {
                setting: trial(opening, route[: cut + 1], arm["books"], setting, keep)
                for setting in ("forward", "backward", "idle")
            }
            for mode, keep in (("retained", True), ("parked", False))
        }
        output[name] = {"receipt": list(dates[cut - 1]), "cut": cut, "trials": result}
    raw = json.dumps(output, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced four source preparations, each with six mounted comparisons.")


if __name__ == "__main__":
    assert __debug__
    main()
