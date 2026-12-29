"""Acquire four preregistered nine-cell receiver mountings with bilateral prices."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE / "acquire.py"))
LAB, RIG, READ, PORTS, T = (BENCH[k] for k in ("LAB", "RIG", "READ", "PORTS", "T"))
A, B, C = PORTS
SETTINGS = [*PORTS, "held", "mirror"]


def take(width, settings=SETTINGS):
    optical = READ["path_of"](LAB["archive"]["runs"]["1/flight"][0]["history"], 1940)
    prefixes = {}
    trials = {}
    for setting in settings:
        for i in PORTS:
            turned = B if setting == "held" and i == A else None
            if setting == "mirror" and i == B:
                turned = A
            if setting in PORTS and setting != i:
                turned = setting
            for j in PORTS:
                mesh, ids, rail = BENCH["setup"](width, 1, i, j, False, False)
                if turned is not None:
                    h = mesh.hand.copy()
                    h[ids[turned]] = (h[ids[turned]] + 1) % 3
                    mesh = replace(mesh, hand=h)
                base = LAB["SP"]["Settlement"](mesh).advance()
                assert base.settled and not base.credit.any()
                opening = {v: BENCH["price"](base, ids, v) for v in (*PORTS, T)}
                for kind, path in (
                    ("flight", [*optical[:-1], *rail, T]),
                    ("direct", [i, T]),
                ):
                    grants = [ids[path[0]]]
                    bank = LAB["reserve"](base, grants)
                    LAB["admit"](bank, grants, limit=0)
                    bank.advance(limit=len(path) - 1 + path[0] % 2)
                    assert bank.credit[ids[T]] == 1 and bank.debit[ids[T]] == 0
                    raw = RIG["serialize"](LAB["book"](bank), path)
                    assert prefixes.setdefault(f"{i}/{kind}", raw) == raw
                    payout = BENCH["one"](bank, ids, T, j)
                    out = BENCH["OUTSIDE"][j]
                    # The payee of j is read from its actual new issue byte.
                    before = int(bank.credit.sum()), int(bank.debit.sum())
                    bank.advance(limit=1)
                    assert (int(bank.credit.sum()), int(bank.debit.sum())) == (
                        before[0] + 1,
                        before[1] + 1,
                    )
                    assert bank.debit[ids[j]] == int(j == i) + 1
                    op = int(bank.words(ids[j])[-1])
                    v = LAB["peers"](j)[op]
                    assert v in (T, out)
                    reply = [op, int(bank.words(ids[v])[-1])]
                    final = {u: BENCH["price"](bank, ids, u) for u in (T, out)}
                    words = {u: bank.words(ids[u]).tobytes().hex() for u in {T, j, out}}
                    trials[f"{setting}/{i}/{j}/{kind}"] = [
                        opening,
                        payout,
                        reply,
                        words,
                        final,
                    ]
    return {"prefixes": prefixes, "trials": trials}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "series.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Replayed all 45 optical pulses and 45 local controls at both physical widths."
    )
