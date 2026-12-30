"""Forward the actual long-flight deposit and report U's two local questions to Z."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LONG = run_path(str(HERE.parent / "acquire.py"))
N = LONG["N"]
L, U, Z, V = 32676876, 32670739, 32670748, 32670751
EARLY, LATE = 32673408, 32677859


def questions(local_pages):
    ab, ac = (local_pages.get(str(k)) for k in (3, 5))
    authors = {EARLY, LATE}
    return (
        ab is not None and (ac is None or ac[0] not in authors),
        any(page and page[0] == LATE for page in (ab, ac)),
    )


def report(parent, ids, names):
    def arm(mode):
        bank = N["fork"](parent)
        view = N["View"](*(getattr(bank, k).ctypes.data for k in N["FIELDS"]))

        def command(values):
            spec = np.asarray(values, dtype=np.int32)
            code = N["native"]().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                spec.ctypes.data,
                len(spec),
            )
            assert code == 0

        def record(u):
            return LONG["local"](bank, ids[u], names)

        def since(before):
            return LONG["ORIG"]["delta"](bank, before, names)

        initial = {str(u): record(u) for u in (L, U, Z, V)}
        prefix = bank.debit + bank.credit
        if mode != "shutter":
            command([ids[L]])
        forward = since(prefix)
        accepted = record(U)
        measured = questions(accepted["pages"])
        answers = measured if mode != "constant" else (True, True)
        command([-ids[U] - 1, 7, -ids[V] - 1, 7])
        rounds = []
        for early in answers:
            before = bank.debit + bank.credit
            for payer in (U, V) if early else (V, U):
                command([ids[payer]] * 3)
            rounds.append(since(before))
        final = record(Z)
        touched = {int(h) for row in (forward, *rounds) for h in row} | {L, U, Z, V}
        roster = {
            str(u): [
                [names.get(int(j)) for j in field[ids[u]]]
                for field in (bank.near, bank.priority)
            ]
            for u in touched
        }
        return dict(
            initial=initial,
            forward=forward,
            accepted=accepted,
            rounds=rounds,
            final=final,
            roster=roster,
        )

    return {mode: arm(mode) for mode in ("active", "shutter", "constant")}


def capture():
    data = {}
    archives = {
        k: json.loads(gzip.decompress((HERE.parent / v).read_bytes()))
        for k, v in (("ordinary", "books.json.gz"), ("held", "singleton.json.gz"))
    }
    for width in (3, 4):
        for sense in (-1, 1):
            for setting in (*LONG["FILTERS"], *LONG["HELD"]):
                opening = LONG["prepare"](width, sense, setting)
                old = archives["held" if setting in LONG["HELD"] else "ordinary"][
                    str(sense)
                ]["rows"]
                for bit in (2, 4):
                    for slot in ("early", "late"):
                        key = f"{setting}/{bit}/{slot}"
                        row = LONG["one"](
                            opening, sense, bit, slot, after_receipt=report
                        )
                        data[f"{width}/{sense}/{key}"] = row.pop("report")
                        assert json.loads(json.dumps(row)) == old[key]
    return data


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Recovered all original long-flight books and the three reporting arms.")
