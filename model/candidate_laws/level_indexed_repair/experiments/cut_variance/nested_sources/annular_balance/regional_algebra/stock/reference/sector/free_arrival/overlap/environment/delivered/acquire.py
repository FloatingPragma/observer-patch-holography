"""Verify post-survey communication from 55 to 2 on native bounded 202 panels."""

from argparse import ArgumentParser
from copy import deepcopy
from dataclasses import replace
import gzip
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
CODE = run_path(str(HERE / "read.py"))


def send(law, trial, warm, mode):
    truth = CODE["answer"](trial.words(55)[int(warm.credit[55] + warm.debit[55]) :])
    flags = (1, 2) if mode == "send" else (2, 1)
    if mode != "silent":
        trial.mask[55] |= flags[truth]
    output = []
    for u in CODE["PATH"]:
        old = trial.credit + trial.debit
        law["advance_reserved"](trial, [u], reverse=(mode != "send"))
        assert trial.settled
        new = trial.credit + trial.debit
        output.append(
            {
                str(h): trial.words(h)[old[h] : new[h]].tobytes().hex()
                for h in map(int, np.flatnonzero(new != old))
            }
        )
    return output


def acquire():
    c = CODE
    base = c["BASE"]
    law = run_path(str(c["R"]["CUT"] / "acquire.py"))
    prefix = base["load"](c["ENV"].parent / "prior-1522.json.gz")
    opening = law["prepare"](202, seed=1522, stock=4, reverse_priority=True)
    warm = law["Settlement"](
        replace(opening, mask=opening.mask & np.uint8(28))
    ).advance()
    assert warm.settled
    assert base["PRE"]["ledger"](warm) == {
        k: f"{int(v, 16) & 231:02x}" for k, v in prefix.items()
    }
    starts = sorted(map(int, next(iter(c["PANEL"].values()))))
    reserve = law["reserve"](warm, [0, 3, 9, 4, 6, *starts, *c["PATH"]])
    result = {}
    for key in c["R"]["KEYS"]:
        mask, donor = map(int, key.split("/"))
        bank = deepcopy(reserve)
        law["advance_reserved"](
            bank, [donor, *(h for j, h in enumerate((9, 4, 6)) if mask & (1 << j))]
        )
        assert bank.settled
        assert law["paid_words"](warm, bank) == c["cleared"](c["SOURCE"][key]["source"])
        rows = {}
        for u in starts:
            trial = deepcopy(bank)
            law["advance_reserved"](trial, [u])
            assert trial.settled
            assert law["paid_words"](bank, trial) == c["cleared"](
                c["PANEL"][key][str(u)]
            )
            probes = {}
            if key in ("2/0", "3/0") and u in (105, 113):
                for mode in ("swap", "silent"):
                    probes[mode] = send(law, deepcopy(trial), warm, mode)
            probes["send"] = send(law, trial, warm, "send")
            rows[str(u)] = probes
        result[key] = rows
        print(key, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    args = ArgumentParser(description=__doc__)
    args.add_argument("--record", action="store_true")
    options = args.parse_args()
    raw = CODE["BASE"]["PRE"]["raw"](acquire())
    path = HERE / "reports.json.gz"
    if options.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
