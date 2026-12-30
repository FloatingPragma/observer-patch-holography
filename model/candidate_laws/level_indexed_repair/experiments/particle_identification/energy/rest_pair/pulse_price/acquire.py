"""Settle new clock purchases and separate bids from the original paid opening."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
BASE = run_path(str(HERE.parent / "read.py"))
P, M, K = LAB["P"], LAB["M"], LAB["K"]
SIDE = 32674332


def panel(width, rev, reverse):
    roster = {}

    def record(bank, ids, u):
        if str(u) in roster:
            return
        payers = bank.a.priority[ids[u]]
        incoming = [2*bank.a.names[j//2] + int(j)%2 for j in payers if j >= 0]
        doors = list(P.chart(u))
        assert set(incoming) <= set(doors) and (width == 3 or len(incoming) == 3)
        roster[str(u)] = [doors, incoming]

    def buy(bank, ids, funds):
        grants = [ids[u] for u in funds]
        shot = P.reserve(bank, grants)
        P.advance_reserved(shot, grants, reverse=reverse)
        assert shot.settled and not shot.remaining and not shot.stock[shot.a.sink], (width, funds)
        cut = bank.credit + bank.debit
        words = {}
        for j in np.flatnonzero(shot.credit + shot.debit != cut):
            u = 2*shot.a.names[j//2] + int(j)%2
            record(bank, ids, u)
            words[str(u)] = shot.words(int(j))[cut[j]:].tobytes().hex()
        return shot, words

    result = {}
    for mode in ("normal", "resident", "side"):
        base, ids = LAB["opening"](width, rev, mode, True)
        if mode == "side":
            hand = base.a.hand.copy()
            assert hand[ids[SIDE]] == 0
            hand[ids[SIDE]] = 2
            base = P.Settlement(replace(base.a, hand=hand)).advance()
        for u in (*LAB["MAIN"], *BASE["PROBES"]):
            record(base, ids, u)
        result[mode] = {}
        for label in (("",) if mode == "side" else ("", "A", "B", "AB", "substitute")):
            rest, capture = buy(base, ids, BASE["INPUT"][label])
            row = {"capture": capture}
            for setting in ("", "A", "B", "AB"):
                probes = [u for k, u in zip("AB", BASE["PROBES"]) if k in setting]
                loaded, probe = buy(rest, ids, probes)
                tests = []
                for n in range(3):
                    paid, bid = buy(loaded, ids, [M]*n)
                    tests.append([bid, buy(paid, ids, [K])[1]])
                clocks = {str(n): buy(rest, ids, probes + [K]*n)[1] for n in (13, 16, 19)}
                row[setting] = {"probe": probe, "tests": tests, "clocks": clocks}
            result[mode][label] = row
    return {"roster": roster, "panels": result}


def main(record):
    data = {}
    for width in (3, 5):
        data[str(width)] = [panel(width, rev, False) for rev in (False, True)]
        assert data[str(width)] == [panel(width, rev, True) for rev in (False, True)]
    archive = HERE / "books.json.gz"
    if record:
        with archive.open("xb") as out:
            out.write(gzip.compress(json.dumps(data, sort_keys=True,
                                               separators=(",", ":")).encode(), mtime=0))
    assert BASE["load"](archive) == data
    print("Both widths, priorities and service enumerations verified.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    main(bool(sys.argv[1:]))
