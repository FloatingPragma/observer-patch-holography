"""Native work readings on copies of two existing preparations, with both traversals."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(
    str(run_path(str(HERE / "acquire.py"))["TWINS"] / "exchange/visits/meter.py")
)
R = M["R"]
A, N = R["A"], R["N"]
OUT = HERE / "prices.json.gz"
CASES = (
    ("one", 1, {8: (239, 240, 241), 10: (117, 118, 119)}),
    ("books", 390, {23: (200,), 21: (98,)}),
)


def measure(row, targets, reverse):
    pr, pair, h, first, u, dose, m, cut, words, reports = row
    a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
    hand, s = a.hand.copy(), a.stock.copy()
    for v, k in zip(R["IDS"], h, strict=True):
        hand[idx[v]] = k
        s[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=hand)), [idx[u]])
    A["FUND"](b, [idx[u]], reverse=reverse)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y, i = map(int, (idx[first], idx[59 - first], idx[pair[1]]))
    n = R["D"]["C"]["T"]["BUDGET"]
    end = 2 * R["D"]["C"]["T"]["TURNS"]
    r = N["reserve"](b, {x: n, y: n, i: dose})
    A["FUND"](r, {x: n}, limit=1 + (first - int(r.progress[0])) % 2, reverse=reverse)
    A["FUND"](r, {y: n}, limit=1, reverse=reverse)
    funded = False
    bills = {str(v): [] for v in targets}
    for _ in range(2, end):
        if not funded and r.credit[i] >= m:
            assert len(r.words(i)) == cut
            A["FUND"](r, {i: dose}, limit=1, reverse=reverse)
            funded = True
        else:
            r.advance(limit=1, reverse=reverse)
        for v, stops in targets.items():
            done = bills[str(v)]
            if len(done) < len(stops) and len(r.words(idx[v])) >= stops[len(done)]:
                done.append(M["sale"](r, idx, v))
    assert funded and not r.remaining and r.funding_log[i, cut] == (dose,)
    assert [r.words(idx[v]).tobytes().hex() for v in R["IDS"]] == words
    assert [
        r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))
    ] == reports
    return bills


def collect():
    result = []
    for name, index, targets in CASES:
        row = json.loads(decompress((M["HERE"] / (name + ".json.gz")).read_bytes()))[
            index
        ]
        bills = measure(row, targets, False)
        assert bills == measure(row, targets, True)
        result.append(bills)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
