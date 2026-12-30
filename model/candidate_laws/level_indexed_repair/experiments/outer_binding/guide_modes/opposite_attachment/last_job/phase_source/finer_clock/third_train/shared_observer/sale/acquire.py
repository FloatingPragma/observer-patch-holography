"""Buy three jobs on copies at observer 33's signed cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
G, PAY = LAB["G"], LAB["PAY"]
HOME = 33


def sell(parent, withdrawal, replacement):
    bank = G["reserve"](parent, {HOME: 4})
    start = bank.debit + bank.credit
    for _ in range(withdrawal):
        assert bank.stock[HOME] > 1
        LAB["PARTICLE"]["LAB"]["park"](bank, HOME)
    funds = []

    def admit():
        pos = int((bank.debit[HOME] + bank.credit[HOME]) - start[HOME])
        G["advance_reserved"](bank, [HOME], limit=0)
        assert bank.funding_log[(HOME, int(start[HOME]) + pos)][-1] == 1
        funds.append(pos)

    if replacement:
        admit()
    attempts = []
    for _ in range(3):
        before = int(bank.debit[HOME] + bank.credit[HOME])
        status = PAY["mounted"](bank, [HOME])
        attempts.append(status)
        if status == 8:
            assert int(bank.debit[HOME] + bank.credit[HOME]) == before
            admit()
            status = PAY["mounted"](bank, [HOME])
        assert status == 0
    return dict(
        withdrawn=withdrawal,
        replacement=replacement,
        attempts=attempts,
        funds=funds,
        books=PAY["words"](bank, start),
    )


def at_cut(name, amount, setup):
    marked = amount > 0
    signature = bytes((3, 4)) if marked else bytes((3,))
    rows = []
    for reverse in (False, True):
        bank, base = LAB["acquire"](
            setup,
            name == "gravity",
            amount,
            reverse,
            later=True,
            until=lambda b, v: bytes(b.words(HOME)[v[HOME] :]) == signature,
        )
        settings = (
            ((0, False), (1, False), (2, False)) if marked else ((0, False), (0, True))
        )
        offers = [sell(bank, withdraw, replace) for withdraw, replace in settings]
        rows.append(dict(prefix=PAY["words"](bank, base), offers=offers))
    assert rows[0] == rows[1]
    return rows[0]


def acquire(extra):
    trials = {}
    for name in ("gravity",) if extra else ("gravity", "356", "358"):
        setup = LAB["prepare"](name)
        for amount in (4,) if extra else (0, 3 if name == "gravity" else 4):
            trials[f"{name}/{amount}"] = at_cut(name, amount, setup)
    return trials


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a first acquisition.")
    for extra, filename in ((False, "books.json.gz"), (True, "four.json.gz")):
        archive = HERE / filename
        raw = json.dumps(acquire(extra), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(archive.read_bytes())
    print(
        "18 sales reproduced in both service orders, including equal funding across laboratories."
    )
