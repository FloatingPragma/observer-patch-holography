"""Spend each scheduled unit on one uninterrupted native bank."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
BASE = run_path(str(F["REC"].parents[1] / "acquire.py"))


def acquire(program=None):
    if program is None:
        plan = json.loads((HERE / "forecast.json").read_text())
        program = [
            *F["WARM"],
            *plan["equal"]["payers"],
            *([0] * 5),
            *plan["centre"]["payers"],
        ]
    panel = F["R"]["load"](F["REC"].parents[2] / "books.json.gz")["2026/1"]
    sites = panel["sites"]
    engine = BASE["LAB"]
    bare = BASE["make_opening"](2026, True, panel)
    hand = bare.a.hand.copy()
    hand[sites] = [0] * 4
    origin = engine["Settlement"](replace(bare.a, hand=hand)).advance()
    assert origin.settled and not origin.credit.any() and not origin.debit.any()
    # Reserve tape capacity once. The native bank admits only the named unit
    # at each local cut, even when later purchases have already been budgeted.
    bank = engine["reserve"](origin, Counter(program))
    cuts = []
    for count, u in enumerate(program, 1):
        begin = int(bank.credit[u] + bank.debit[u])
        engine["advance_reserved"](bank, {u: 1})
        assert bank.settled and bank.funding_log[u, begin] == (1,)
        assert not any(
            getattr(bank, key).any() for key in ("mask", "page", "offer", "ack")
        )
        assert (
            all(bank.stock[v] == 1 for v in sites)
            and bank.stock[panel["sink"]] == count
        )
        cuts.append([int(bank.credit[v] + bank.debit[v]) for v in sites])
    assert len(bank.funding_log) == len(program) and not bank.remaining
    return {
        "cuts": cuts,
        "books": [bank.words(u).tobytes().hex() for u in sites],
        "funding": sorted((u, t, *units) for (u, t), units in bank.funding_log.items()),
        "collector": int(bank.stock[panel["sink"]]),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All funded grants on the single continuing bank reproduced.")
