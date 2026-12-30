"""Let W's last science inlet issue the clock ticket carrying the source mark."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
W, V, K, B, J = BASE["RADAR"]["PILOT"]
X, S, H = BASE["RADAR"]["X"], BASE["S"], BASE["H"]
PRE = BASE["RADAR"]["SCIENCE"][-3]
TURNS = 15


def shot(original, ids, mode):
    bank = BASE["FORK"](original)
    names = {int(i): int(u) for u, i in ids.items()}
    w, v, s, h = map(ids.get, (W, V, S, H))
    assert not bank.mask.any() and bank.stock[s] == 1
    bank.priority = bank.priority.copy()
    bank.priority[w] = [v, h, s]
    bank.a = replace(bank.a, priority=bank.priority)
    bank.mask[ids[J]] = 3 if mode == "both-J" else 1
    bank.mask[ids[X]] = 0 if mode == "both-J" else 2
    bank.stock[h] = 1 + 3 * 17
    if mode != "unpowered":
        bank.stock[s] += 3 * TURNS
    assert bank.near[s, bank.hand[s]] == w
    bank.stock[w] += 1
    bank.progress[1] = 0
    drv = BASE["DRIVE"]
    backend = drv["native"]().advance
    view = drv["View"](*(getattr(bank, k).ctypes.data for k in drv["FIELDS"]))
    init = bank.credit + bank.debit
    total = int(bank.stock.sum())
    hold = command = returned = False
    turns = regular = 0
    retire = {}
    custody = []
    for _ in range(37):
        before = bank.credit + bank.debit
        err = backend(
            ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        )
        assert err == 0, err
        words = {
            int(i): list(map(int, bank.words(i)[before[i] :]))
            for i in np.flatnonzero(before != bank.credit + bank.debit)
        }

        def receipts(at, payer):
            return [
                n
                for n in words.get(at, ())
                if 3 <= n % 8 < 6 and bank.priority[at, n % 8 - 3] == payer
            ]

        def withdraw(at):
            assert bank.stock[at] > 0
            bank.stock[at] -= 1
            bank.stock[bank.a.sink] += 1

        for m in (h, s):
            outs = [n % 8 for n in words.get(m, ()) if n % 8 < 3]
            if m == h and outs:
                turns += 1
            if m == s and len(outs) == 3:
                regular += 1
            if len(outs) == 3:
                assert set(outs) == {0, 1, 2}
                for dest in bank.near[m]:
                    assert len(receipts(dest, m)) == 1
                    withdraw(dest)
                    k = f"{names[m]}/{names[int(dest)]}"
                    retire[k] = retire.get(k, 0) + 1
            elif outs:
                # The extra science pays this at the S detector after regular drive.
                assert m == s and outs == [list(bank.near[s]).index(w)]
                assert mode == "unpowered" or regular == TURNS
                withdraw(w)
        if not command and not hold and receipts(v, ids[K]):
            assert bank.stock[v] == 2
            withdraw(v)
            hold = True
            custody.append(["hold", turns])
        launch = 9 if mode == "late" else 8
        if (
            not command
            and mode != "withheld"
            and (hold or mode == "forced")
            and turns == launch
            and receipts(w, h)
        ):
            assert bank.stock[w] == 1
            bank.stock[w] += 3
            total += 3
            command = True
            custody.append(["command", turns])
        elif command and not returned and receipts(v, w):
            if hold:
                bank.stock[bank.a.sink] -= 1
                bank.stock[v] += 1
            for other in (h, s):
                assert len(receipts(other, w)) == 1
                withdraw(other)
            assert bank.stock[v] == (3 if hold else 2)
            returned = True
            custody.append(["open", turns, int(hold)])
        elif command and receipts(w, v):
            withdraw(w)
        assert int(bank.stock.sum()) == total and bank.stock.min() >= 0
        if turns == 17:
            break
    assert turns == 17 and regular == (0 if mode == "unpowered" else TURNS)
    changed = np.flatnonzero(init != bank.credit + bank.debit)

    def chart(a, i):
        return [names.get(int(t)) for t in a[i]]

    return dict(
        pages={names[i]: bank.words(i)[init[i] :].tobytes().hex() for i in changed},
        charts={
            names[i]: [chart(bank.near, i), chart(bank.priority, i)] for i in changed
        },
        retired=retire,
        custody=custody,
    )


def campaign(width):
    answer = {}
    for sense in (-1, 1):
        for source, modes in (
            ("direct", ("clock", "unpowered", "both-J")),
            ("mirror", ("clock", "late", "withheld", "unpowered")),
            ("side", ("clock",)),
            ("miss", ("clock", "forced")),
        ):
            op, ids = BASE["cut"](width, sense, source)
            for mode in modes:
                answer[f"{sense}/{source}/{mode}"] = shot(op, ids, mode)
    return answer


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    a = campaign(8)
    assert a == campaign(9)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"Both collars reproduce {len(a)} marked coast histories, all at fixed inlet priority."
    )
