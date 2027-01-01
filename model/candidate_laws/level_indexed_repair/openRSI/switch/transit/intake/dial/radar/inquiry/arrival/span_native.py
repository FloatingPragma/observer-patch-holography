"""Move the intervention along 38's receipt clock. Keep 40 and 23 registered."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
OUT = HERE / "spans.json.gz"
MENU = [
    (0, 0),
    *((k, 6 - k) for k in range(2, 7)),
    (1, 0),
    (2, 0),
    (3, 0),
    (4, 0),
    (5, 0),
    (1, 5),
    (0, 6),
]
SHIFT = (0, 1, 2, 4, 8, 16, 24, 30)


def take(a, idx, n, first, later, reverse, scale=1, after=None):
    hand = (0, 0, 0, 2, 0, 0, 0, 1)
    cash = A["prepare"](a, idx, hand, (21, 38), 21, reverse)
    x, y, p = map(int, (idx[40], idx[19], idx[38]))
    fund = A["A"]["FUND"]
    total = first + later
    bank = A["N"]["reserve"](
        cash, {x: 600 * scale, y: 600 * scale, **({p: total} if total else {})}
    )
    fund(bank, {x: 600 * scale}, limit=1 + int(bank.progress[0]) % 2, reverse=reverse)
    assert bank.debit[x] == 3 and bank.debit[y] == 0
    fund(bank, {y: 600 * scale}, limit=1, reverse=reverse)
    steps = 2
    cuts = []
    for target, dose in ((7 + 3 * n, first), (8 + 3 * n, later)):
        while bank.credit[p] < target:
            bank.advance(limit=1, reverse=reverse)
            steps += 1
            assert steps < 320 * scale
        book = bank.words(p)
        assert book[-1] >= 3
        pos = len(book)
        cuts.append([target, int(bank.credit[p]), pos, dose])
        fund(bank, {p: dose} if dose else {}, limit=1, reverse=reverse)
        if dose:
            assert bank.funding_log[p, pos] == (dose,)
        steps += 1
    if after is not None:
        after(bank, idx)
    bank.advance(limit=320 * scale - steps, reverse=reverse)
    assert (
        not bank.remaining
        and not bank.settled
        and bank.debit[x] == bank.debit[y] == 480 * scale
    )
    return [
        n,
        first,
        later,
        cuts,
        [bank.words(idx[v]).tobytes().hex() for v in A["IDS"]],
        [
            bank.front[i, : int(bank.credit[u])].tolist()
            for i, u in enumerate((0, a.bea))
        ],
    ]


def collect():
    a, idx = A["A"]["R"]["SWAP"](A["A"]["R"]["A"]["apparatus"](True), 40, 23)
    assert idx[40] == 0 and idx[23] == a.bea
    for n in SHIFT:
        for first, later in MENU:
            result = take(a, idx, n, first, later, False)
            assert take(a, idx, n, first, later, True) == result
            yield result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
