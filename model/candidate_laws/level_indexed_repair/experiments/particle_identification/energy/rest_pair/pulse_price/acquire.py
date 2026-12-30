"""Settle new clock purchases and separate bids from the original paid opening."""

from dataclasses import replace
from itertools import permutations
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


def brackets(rest, buy, ids, probes, diagnostic):
    stage = rest
    entries = []
    for order in ([probes[0]], [K], [diagnostic], [K]*3, [probes[1]]):
        stage, words = buy(stage, ids, order)
        entries.append(words)
    return entries


def panel(width, rev, reverse, family, mark=None, priority=None):
    roster = {}
    cuts = family != "books"
    transfer = family in ("transfer", "inlet", "priority", "match")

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
    if family == "match":
        settings = [("normal", 0), ("resident", 0)]
    for mode, door in settings:
        mount = "normal" if family == "match" else mode
        base, ids = LAB["opening"](width, rev, mount, True)
        if door:
            hand = base.a.hand.copy()
            assert hand[ids[SIDE]] == 0
            hand[ids[SIDE]] = door
            base = P.Settlement(replace(base.a, hand=hand)).advance()
        if priority is not None:
            incoming = base.a.priority.copy()
            incoming[ids[M]] = [ids[u] for u in priority]
            base = P.Settlement(replace(base.a, priority=incoming)).advance()
        if mark is not None:
            mask = base.a.mask.copy()
            sources = list(base.a.sources)
            assert mask[sources[0]] == 1 and not mask[ids[mark]]
            mask[sources[0]] = 0
            sources[0] = ids[mark]
            mask[sources[0]] = 1
            base = P.Settlement(replace(base.a, mask=mask, sources=sources)).advance()
        for u in (*LAB["MAIN"], *BASE["PROBES"]):
            record(base, ids, u)
        result[f"{mode}/{door}" if cuts else mode] = cases = {}
        menu = ("",) if mode == "side" else ("", "A", "B", "AB", "substitute")
        inputs = {label: BASE["INPUT"][label] for label in menu}
        if transfer:
            inputs = {a+b: [v for v in (x, y) if v is not None]
                      for a, x in zip("-df", (None, BASE["A"], BASE["DONORS"]["A"]))
                      for b, y in zip("-df", (None, BASE["B"], BASE["DONORS"]["B"]))}
        for label, inputs_at_rest in inputs.items():
            if family == "match":
                if "d" in label and "f" in label:
                    continue
                hand = base.a.hand.copy()
                for route, arm in zip((LAB["F"], LAB["G"]), label, strict=True):
                    if arm != "f":
                        for u in route[:-1]:
                            hand[ids[u]] = (hand[ids[u]] + 1) % 3
                origin = P.Settlement(replace(base.a, hand=hand)).advance()
                rest, capture = buy(origin, ids, inputs_at_rest)
                rest, changes = buy(rest, ids, [M] if mode == "resident" else [])
                assert not changes
            else:
                rest, capture = buy(base, ids, inputs_at_rest)
            row = {"capture": capture}
            for setting in (("AB",) if transfer else ("", "A", "B", "AB")):
                probes = [u for k, u in zip("AB", BASE["PROBES"]) if k in setting]
                loaded, probe = buy(rest, ids, probes)
                if family == "inlet":
                    row[setting] = {
                        "probe": probe,
                        "clocks": {str(n): buy(rest, ids, probes + [K]*n)[1]
                                   for n in (14, 15, 17)},
                        "later": {str(n): buy(loaded, ids, [K]*n)[1] for n in (14, 15, 17)},
                    }
                    continue
                tests = []
                for n in range(3):
                    paid, bid = buy(loaded, ids, [M]*n)
                    tests.append([bid, buy(paid, ids, [K])[1]])
                doses = (14, 17) if transfer else (13, 16, 19)
                if priority is not None:
                    doses = (12, 16)
                if family == "match":
                    doses = (13, 16, 19)
                clocks = {str(n): buy(rest, ids, probes + [K]*n)[1] for n in doses}
                row[setting] = data = {"probe": probe, "tests": tests, "clocks": clocks}
                if cuts and family != "match":
                    data["later"] = {str(n): buy(loaded, ids, [K]*n)[1] for n in doses}
                    if transfer:
                        data["brackets"] = {
                            str(site): [brackets(rest, buy, ids, order, site)
                                        for order in (probes, probes[::-1])]
                            for site in (M, 32676884)}
                    if mode == "normal" and not door and label == "" and setting == "AB":
                        data["sweep"] = {str(n): buy(rest, ids, probes + [K]*n)[1]
                                         for n in range(11)}
            cases[label] = row
    return {"roster": roster, "panels": result}


def main(record, name):
    def run(width, rev, reverse):
        if name == "inlet":
            return {str(mark): panel(width, rev, reverse, name, mark)
                    for mark in (None, BASE["PROBES"][1], SIDE)}
        if name == "priority":
            return {"/".join(map(str, order)): panel(width, rev, reverse, name, priority=order)
                    for order in permutations(P.chart(M))}
        return panel(width, rev, reverse, name)

    data = {}
    for width in (3, 5):
        data[str(width)] = [run(width, rev, False) for rev in (False, True)]
        assert data[str(width)] == [run(width, rev, True) for rev in (False, True)]
    archive = HERE / f"{name}.json.gz"
    if record:
        with archive.open("xb") as out:
            out.write(gzip.compress(json.dumps(data, sort_keys=True,
                                               separators=(",", ":")).encode(), mtime=0))
    assert BASE["load"](archive) == data
    print("Both widths, priorities and service enumerations verified.")


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    choices = parser.add_mutually_exclusive_group()
    for family in ("cuts", "transfer", "inlet", "priority", "match"):
        choices.add_argument("--"+family, action="store_const", const=family, dest="family")
    args = parser.parse_args()
    main(args.record, args.family or "books")
