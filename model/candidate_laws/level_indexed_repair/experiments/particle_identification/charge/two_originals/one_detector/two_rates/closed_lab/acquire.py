"""Reproduce the complete four-observer inputs to ordinary mounted service."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE.parent / "acquire.py"))
LAB = (0, 11, 14, 18)


def projection(bank):
    """Include every semantic field read by an internal mounted payment."""
    assert bank.a.bea == 11
    per_site = (
        "near",
        "priority",
        "stock",
        "hand",
        "sent",
        "credit",
        "debit",
        "mask",
        "page",
        "known",
    )
    shared = ("offer", "ack", "first", "direct")
    assert set(SRC["FIELDS"]) == set(
        per_site + shared + ("start", "tape", "front", "progress")
    )
    result = {key: getattr(bank, key)[list(LAB)].tolist() for key in per_site}
    result.update({k: getattr(bank, k).tolist() for k in shared})
    result["tape"] = [bank.words(h).tobytes().hex() for h in LAB]
    result["front"] = [
        bank.front[i, : bank.credit[h]].tolist() for i, h in enumerate(LAB[:2])
    ]
    result["opening"] = [
        [int(bank.opening_stock[h]), int(bank.a.hand[h]), int(bank.a.mask[h])]
        for h in LAB
    ]
    result["funding"] = [
        [u, i, list(n)] for (u, i), n in bank.funding_log.items() if u in LAB
    ]
    return result


def trial(cold, donor):
    stopped = SRC["stopped"](cold, donor)
    # Writable journal capacity for the *entire* later stress test. These are
    # unspent reservations. Mounting only admits the separately written grants.
    bank = SRC["reserve"](stopped, {h: 630 for h in LAB})
    view = SRC["View"](*(getattr(bank, k).ctypes.data for k in SRC["FIELDS"]))

    def command(*actions):
        data = np.asarray(actions, dtype=np.int32)
        return SRC["native"]().mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            data.ctypes.data,
            len(data),
        )

    def buy(h):
        needed = max(0, 2 - int(bank.stock[h]))
        if needed:
            version = int(bank.credit[h] + bank.debit[h])
            prev = bank.funding_log.get((h, version), ())
            assert command(-h - 1, needed, h) == 0
            bank.funding_log[h, version] = (*prev, needed)
        else:
            assert command(h) == 0

    assert command(5) == 0
    assert bank.credit[0] == 1 and bank.stock[0] == 1
    cut = projection(bank)
    assert command(0) == 8  # no sufficient funding at Ada
    assert projection(bank) == cut
    buy(0)
    buy(11)
    assert list(bank.credit[[0, 11]]) == [2, 1]
    direct = projection(bank)
    witnesses = bank.witnesses()
    local_direct = [list(bank.journal(u)) for u in LAB]

    for _ in range(204):
        for u in (11, 11, 11, 0, 0, 0):
            buy(u)
        # Selection depends on the paid local notebook.
        buy((14, 18)[int(bank.credit[11]) % 2])
    assert bank.credit[0] > 200 and bank.credit[11] > 200
    assert bank.direct[4] > 0 and bank.direct[5] > 0
    full = projection(bank)
    return dict(
        cut=cut,
        direct=direct,
        witnesses=witnesses,
        directBooks=local_direct,
        stress=full,
    )


def capture():
    data = []
    for reverse in (False, True):
        for uniform in (False, True):
            cold, _ = SRC["OLD"]["commission"](False, reverse, None, uniform)
            rows = {str(d): trial(cold, d) for d in SRC["DONORS"]}
            assert rows["6"] == rows["4"] and rows["12"] == rows["34"]
            assert (rows["6"] == rows["12"]) == uniform
            data.append(dict(reverse=reverse, uniform=uniform, rows=rows))
    return data


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    record = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "cuts.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(record, mtime=0))
    assert record == gzip.decompress(path.read_bytes())
    print(
        "16 true common-intake cuts; reciprocal confirmation and capture through Ada credit 200 verified."
    )
