"""Offer only ordinary issue opportunities to D, C and X on stopped copies."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from json import dumps
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
M = run_path(str(LAB / "price_current/check.py"))
P = M["P"]
T = M["LOOPS"]["T"]
FILE = HERE / "requests.json.gz"
U, C, X, H, V, Y, D, PAYER = 65180, 65183, 65176, 65165, 65166, 65163, 65178, 65157
WHO = {"D": D, "C": C, "X": X}
PLANS = ("DCDXDCD", "DD", "DDCXDCD", "DDCXCDD")


def run():
    r = run_path(str(LAB / "passive_run.py"))
    openings = r["openings"]()
    pay = r["LAB"]["PAY"]
    passive = P["load"]()
    pulses = T["archive"](2) | T["archive"](3)
    rows = []
    for rev in (False, True):
        base, nodes, ring, shifts, _ = r["prepare"](202, rev)
        for flip in (False, True):
            chart = P["layout"](202, flip)[0]
            actors = sorted(
                set(WHO.values()) | {v for w in WHO.values() for v in chart[w][0]}
            )
            ref = list(P["trials"](passive[f"202/{int(rev)}/{int(flip)}"]))
            for i, trigger in [(i, "") for i in range(96)] + [
                (3, s) for s in T["CASES"] + T["OTHER"]
            ]:
                amounts, doors = openings[i]
                hot = r["FULL"]["launch"](
                    base,
                    nodes,
                    ring,
                    amounts,
                    [(a + b) % 3 for a, b in zip(doors, shifts, strict=True)],
                )
                priority = hot.a.priority[:, ::-1] if flip else hot.a.priority
                bank = type(hot)(
                    replace(
                        hot.a, sources=[], mask=hot.a.mask * 0, priority=priority.copy()
                    )
                )
                if trigger:
                    vec = pulses[202, rev, flip, trigger]
                    old = {int(k): bytes.fromhex(w) for k, w in vec[2].items()}
                    for n, _, tickets in vec[0]:
                        while bank.credit[nodes[X]] < 3 * n:
                            assert not bank.settled
                            bank.advance(reverse=rev, limit=1)
                        assert bank.credit[nodes[X]] == 3 * n
                        for q, given in zip(
                            (X,) if "a" in trigger else (X, H), tickets, strict=True
                        ):
                            ticket = pay(bank, nodes[q])
                            assert (list(map(int, ticket)) if ticket else None) == given
                else:
                    old = {w: word.translate(P["STRIP"]) for w, word in ref[i].items()}
                slot = 3 + chart[U][1].index(PAYER)
                stops = []
                for k in (5, 6):
                    while bank.words(nodes[U]).tobytes().count(slot) < k:
                        assert not bank.settled
                        bank.advance(reverse=rev, limit=1)
                    lengths = [len(bank.words(nodes[v])) for v in actors]
                    assert all(
                        old[v].startswith(bank.words(nodes[v]).tobytes()) for v in old
                    )
                    tests = []
                    for plan in PLANS:
                        copy = deepcopy(bank)
                        jobs = []
                        for letter in plan:
                            ticket = pay(copy, nodes[WHO[letter]])
                            jobs.append(list(map(int, ticket)) if ticket else None)
                        book = [
                            copy.words(nodes[v])[n:].tobytes().hex()
                            for v, n in zip(actors, lengths, strict=True)
                        ]
                        tests.append([jobs, book])
                    stops.append([lengths, tests])
                bank.advance(reverse=rev)
                assert bank.settled and all(
                    bank.words(nodes[v]).tobytes() == word for v, word in old.items()
                )
                rows.append([rev, flip, i, trigger, stops])
            print(rev, flip, len(rows), flush=True)
    return dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = run()
    if sys.argv[1:] == ["--record"]:
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
