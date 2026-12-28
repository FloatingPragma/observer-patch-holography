"""Measure signed face response and subsequent free service on a Level 202 flight."""

import gzip
import json
from dataclasses import replace
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "resonance/acquire.py"))
BENCH = LAB["BENCH"]
PEERS, reserve, admit = (LAB[k] for k in ("peers", "reserve", "advance_reserved"))
words = BENCH["words"]
FACE = BENCH["RING"]
ADJACENT = (2037, 2038, 2033, 1992, 1999, 1994)
RIM = sorted(set(FACE + ADJACENT))
CLOCK = 1996
PILOTS = (1619, 2009)


def snapshot(bank, loc):
    prior, reports = words(bank), {}
    for u in RIM:
        funds = {loc(u): 2}
        sample = reserve(bank, funds)
        admit(sample, funds, limit=0)
        while sample.debit[loc(u)] == bank.debit[loc(u)]:
            assert not sample.settled
            sample.advance(limit=1)
        report = {}
        for v, whole in words(sample).items():
            prefix = prior.get(v, "")
            assert whole.startswith(prefix)
            if whole != prefix:
                report[v] = whole[len(prefix) :]
        reports[str(u)] = report
    return {"history": prior, "doorReports": reports}


def science(width, turn, arm):
    mesh, loc, stock, hand = BENCH["base"](width, 2, turn)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    for u in (160, 162, CLOCK):
        stock[loc(u)] = 0
    for u, v in (
        (160, 167),
        (167, 162),
        (185, 162),
        (CLOCK, PILOTS[0]),
        *((p, CLOCK) for p in PILOTS),
    ):
        hand[loc(u)] = PEERS(u).index(v)
    if arm in ("flight", "local"):
        u = BENCH["SOURCE"] if arm == "flight" else 417
        stock[loc(u)] += 1
    start = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert start.settled and not start.mask.any() and not start.credit[loc(CLOCK)]
    out = [snapshot(start, loc)]
    bank = reserve(start, {loc(p): 1 for p in PILOTS})
    for i, p in enumerate(PILOTS, 1):
        admit(bank, {loc(p): 1}, limit=0)
        while bank.credit[loc(CLOCK)] < i:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(CLOCK)] == i
        out.append(snapshot(bank, loc))
    return out


def build(width):
    runs = {}
    sites = set()
    for turn in (-1, 1):
        for arm in ("flight", "local", "blank"):
            cuts = science(width, turn, arm)
            runs[f"{turn}/{arm}"] = cuts
            for cut in cuts:
                sites.update(cut["history"])
                for delta in cut["doorReports"].values():
                    sites.update(delta)
    return {
        "faces": (FACE, ADJACENT),
        "rosters": {u: list(PEERS(int(u))) for u in sites},
        "runs": runs,
    }


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Run with assertions enabled. --record creates the archive.")
    result = build(15)
    assert result == build(16)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if "--record" in sys.argv and not target.exists():
        with target.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Both collars reproduced eighteen clock cuts and 180 independent paid first-door tests."
    )
