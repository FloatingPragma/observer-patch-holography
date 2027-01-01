"""Buy three issues on native copies stopped before intake, after intake and after reply."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "acquire.py"))
M = run_path(str(G["TWINS"] / "exchange/visits/meter.py"))
K, A, N = G["K"], G["A"], G["N"]
OUT = HERE / "jobs.json.gz"


def take(apparatus, idx, h, fill, relay, rev):
    s, hand = apparatus.stock.copy(), apparatus.hand.copy()
    for v, d in zip(K["IDS"], h, strict=True):
        s[idx[v]] = int(v not in K["PAIR"])
        hand[idx[v]] = d
    a = replace(apparatus, stock=s, hand=hand)
    given = [int(idx[u]) for u in fill]
    b = N["reserve"](N["Settlement"](a), given)
    A["FUND"](b, given, reverse=rev)
    assert (
        b.settled
        and b.progress[0] % 2 == 0
        and not b.debit.any()
        and not b.credit.any()
    )
    funds = {int(idx[v]): 600 for v in (19, 40)}
    b = N["reserve"](b, funds)
    A["FUND"](b, funds, limit=(5 if relay == 8 else 4), reverse=rev)
    stops = []
    for k in range(3):
        if k:
            b.advance(limit=1, reverse=rev)
        stops.append(M["sale"](b, idx, relay))
    j = list(b.journal(int(idx[relay])))
    sponsor = 19 if relay == 8 else 40
    returned = list(b.journal(int(idx[sponsor])))
    assert j[stops[1][0] + 1]["contact"] == returned[-1]["contact"]
    assert (
        sum(x["kind"] == "credit" and x["peer"] == a.address(idx[sponsor]) for x in j)
        == 3
    )
    return [stops, j, returned]


def collect():
    reg = {}
    for pr, h, pair, fill, m, *_ in K["load"]():
        if m or tuple(pair) != K["PAIR"] or tuple(h[1:7]) != K["FIRST"][1:7]:
            continue
        for relay, sponsor in ((8, 19), (23, 40)):
            for direct in (False, True):
                who = (relay, sponsor) if direct else (40, 19)
                key = (pr, who)
                if key not in reg:
                    reg[key] = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), *who)
                args = (*reg[key], h, fill, relay)
                got = take(*args, False)
                assert got == take(*args, True)
                yield [pr, h, fill, relay, direct, *got]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    rows = list(collect())
    assert len(rows) == 288
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    print(len(rows), sha256(raw).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
