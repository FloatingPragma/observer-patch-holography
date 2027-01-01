"""Stop the reference kernel at 8's first direct receipt and 19's first echo."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "relay.py"))
TWINS = Path(R["E"]["__file__"]).parent / "twins"
K = run_path(str(TWINS / "check.py"))
A = run_path(str(TWINS / "acquire.py"))
N = A["N"]
OUT = HERE / "stopped.json.gz"


def take(a, idx, row, rev):
    _, hand, pair, fill, m, _, cut, words, _ = row
    h, s = a.hand.copy(), a.stock.copy()
    for v, d in zip(K["IDS"], hand, strict=True):
        h[idx[v]] = d
        s[idx[v]] = int(v not in pair)
    given = [int(idx[v]) for v in fill]
    base = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), given)
    A["FUND"](base, given, reverse=rev)
    assert base.settled and base.progress[0] % 2 == 0
    assert not base.debit.any() and not base.credit.any()
    i = int(idx[23])
    funds = {int(idx[v]): 600 for v in (19, 40)}
    b = N["reserve"](base, {**funds, **({i: 1} if m else {})})
    # 40 pays first, then 19. Stop before 8 can answer.
    A["FUND"](b, funds, limit=2, reverse=rev)
    assert idx[8] == 0 and idx[19] == a.bea
    early = list(b.journal(0))
    (contact,) = [
        x for x in early if x.get("peer") == a.address(a.bea) and x["kind"] == "credit"
    ]
    assert contact["contact"][-1] == 1
    first = contact["peerFirstGateway"]
    assert b.report()["readers"][1]["firstGatewayEcho"] is None
    before = int(b.credit[a.bea])
    steps = 2
    while b.credit[a.bea] == before:
        A["FUND"](b, {}, limit=1, reverse=rev)
        steps += 1
        assert steps < 30
    echo = b.report()["readers"][1]["firstGatewayEcho"]
    immediate = [x for x in b.journal(a.bea) if x["kind"] == "credit"][-1]
    assert immediate["peer"] == a.address(0)
    stop = 2 * m - 1 if m else 320
    A["FUND"](b, {}, limit=stop - steps, reverse=rev)
    if m:
        slot = 3 + list(a.priority[i]).index(idx[40])
        w = b.words(i).tolist()
        assert w.count(slot) == m and len(w) == cut
        A["FUND"](b, [i], limit=320 - stop, reverse=rev)
    assert not b.remaining and not b.settled
    assert words == [b.words(idx[u]).tobytes().hex() for u in K["IDS"]]
    return [
        contact["version"],
        contact["latestForeignCredit"],
        first,
        immediate["version"],
        echo,
        *[b.front[j, : int(b.credit[idx[v]])].tolist() for j, v in enumerate((8, 19))],
    ]


def collect():
    apparatus = {}
    for row in K["load"]():
        pr, hand, pair, fill, m, *_ = row
        if tuple(pair) != K["PAIR"] or tuple(hand[1:7]) != K["FIRST"][1:7]:
            continue
        if pr not in apparatus:
            apparatus[pr] = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 8, 19)
        a, idx = apparatus[pr]
        got = take(a, idx, row, False)
        assert take(a, idx, row, True) == got
        yield [pr, hand, fill, m, *got]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    rows = list(collect())
    assert len(rows) == 360
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if "--record" in sys.argv:
        OUT.write_bytes(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
