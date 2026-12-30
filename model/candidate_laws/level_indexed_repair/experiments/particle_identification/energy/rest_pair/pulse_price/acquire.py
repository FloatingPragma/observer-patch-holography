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


def panel(width, rev, reverse, cuts):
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
    settings = [(m, j) for m in ("normal", "resident") for j in range(3)]
    if not cuts:
        settings = [("normal", 0), ("resident", 0), ("side", 2)]
    for mode, door in settings:
        base, ids = LAB["opening"](width, rev, mode, True)
        if door:
            hand = base.a.hand.copy()
            assert hand[ids[SIDE]] == 0
            hand[ids[SIDE]] = door
            base = P.Settlement(replace(base.a, hand=hand)).advance()
        for u in (*LAB["MAIN"], *BASE["PROBES"]):
            record(base, ids, u)
        result[f"{mode}/{door}" if cuts else mode] = cases = {}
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
                row[setting] = data = {"probe": probe, "tests": tests, "clocks": clocks}
                if cuts:
                    data["later"] = {str(n): buy(loaded, ids, [K]*n)[1] for n in (13, 16, 19)}
                    if mode == "normal" and not door and label == "" and setting == "AB":
                        data["sweep"] = {str(n): buy(rest, ids, probes + [K]*n)[1]
                                         for n in range(11)}
            cases[label] = row
    return {"roster": roster, "panels": result}


def main(record, cuts):
    data = {}
    for width in (3, 5):
        data[str(width)] = [panel(width, rev, False, cuts) for rev in (False, True)]
        assert data[str(width)] == [panel(width, rev, True, cuts) for rev in (False, True)]
    archive = HERE / ("cuts.json.gz" if cuts else "books.json.gz")
    if record:
        with archive.open("xb") as out:
            out.write(gzip.compress(json.dumps(data, sort_keys=True,
                                               separators=(",", ":")).encode(), mtime=0))
    assert BASE["load"](archive) == data
    print("Both widths, priorities and service enumerations verified.")


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--cuts"}:
        raise SystemExit("Enable assertions. Run once with --cuts and once without.")
    main("--record" in sys.argv, "--cuts" in sys.argv)
