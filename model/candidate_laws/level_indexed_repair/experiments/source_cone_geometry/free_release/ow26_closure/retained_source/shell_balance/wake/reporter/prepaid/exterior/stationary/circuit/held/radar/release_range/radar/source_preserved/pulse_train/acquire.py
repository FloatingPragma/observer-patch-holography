"""Record two uninterrupted series of ordinary adjacent payments per preparation."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))


def trains(
    opening,
    pairs,
    loc,
    register,
    words,
    clock,
    bids,
    *,
    count=48,
    modes=("on_reply", "on_clearance"),
    budgets=None,
    edge=None,
):
    from continuation import advance_reserved, reserve

    if edge is None:
        (edge,) = [
            (h, v)
            for h, v in pairs
            if str(h).endswith("788046") and str(v).endswith("788043")
        ]
    assert edge in pairs
    caller, target = edge
    ci, ti = loc(caller), loc(target)
    incoming = 3 + register(target)["incoming"].index(caller)
    outgoing = register(target)["doors"].index(caller)
    result = {}
    for programme in modes:
        stage = opening
        rounds = []
        for budget in budgets if budgets is not None else (6,) * count:
            funds = [ci] * budget
            bank = reserve(stage, funds)
            advance_reserved(bank, funds, limit=0)
            heard = False
            returned = False
            cursor = sum(clock(stage, target))
            while not bank.settled:
                bank.advance(limit=1)
                entries = bank.words(ti)
                for raw in entries[cursor:]:
                    op = int(raw) % 8
                    if op == incoming:
                        heard = True
                    if heard and op == outgoing:
                        returned = True
                cursor = len(entries)
                # Each payment appends both ends before the next legal admission.
                if returned and programme == "on_reply":
                    break
            rounds.append(
                {
                    "words": words(stage, bank),
                    "returned": returned,
                    "cleared": bank.settled,
                    "bids": bids(bank),
                }
            )
            stage = bank
            if programme == "on_reply" and not returned:
                break
        result[programme] = rounds
    return {
        "edge": edge,
        "opening_clocks": [clock(opening, h) for h in edge],
        "rounds": result,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    data = {str(w): SOURCE["mount"](w, continuation=trains) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both three-preparation pulse trains reproduced.")
