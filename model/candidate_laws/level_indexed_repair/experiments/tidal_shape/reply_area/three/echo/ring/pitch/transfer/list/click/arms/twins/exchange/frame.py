"""Stop at 23's first receipt from 40 and at the return, retaining direct frame fields."""

from collections import Counter
from dataclasses import replace
from pathlib import Path
from runpy import run_path
from itertools import groupby
import json
from hashlib import sha256
from gzip import compress, decompress
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "door.py"))
IDS = D["IDS"]
OUT = HERE / "frames.json.gz"


def events(A, a, idx, h, pair, fill, rev):
    s = a.stock.copy()
    d = a.hand.copy()
    for i, v in enumerate(IDS):
        d[idx[v]] = h[i]
        s[idx[v]] = int(v not in pair)
    gifts = [idx[v] for v in fill]
    b = A["RESERVE"](A["N"]["Settlement"](replace(a, stock=s, hand=d)), gifts)
    A["FUND"](b, gifts, reverse=rev)
    assert (
        b.settled
        and not b.debit.any()
        and not b.credit.any()
        and b.progress[0] % 2 == 0
    )
    grants = {int(idx[v]): 600 for v in (40, 19)}
    b = A["RESERVE"](b, grants)
    A["FUND"](b, grants, limit=1, reverse=rev)
    x, y = map(int, (idx[40], idx[23]))
    assert x == 0 and y == a.bea and not b.debit[y]
    direct = next(t for t in b.journal(y) if "peerFirstGateway" in t)
    before = b.report()["readers"][0]["firstGatewayEcho"]
    while not b.credit[x]:
        assert b.debit[x] < 30
        b.advance(limit=1, reverse=rev)
    reply = next(t for t in b.journal(x) if "peerFirstGateway" in t)
    after = b.report()["readers"][0]["firstGatewayEcho"]
    return direct, before, reply, after


def collect():
    A = run_path(str(HERE.parent / "acquire.py"))
    R = A["R"]
    regs = {pr: R["SWAP"](R["A"]["apparatus"](pr), 40, 23) for pr in (False, True)}
    for pr, h, pair, fill, m, *_ in D["cases"]():
        if m:
            continue
        args = (A, *regs[pr], h, pair, fill)
        q = events(*args, False)
        assert q == events(*args, True)
        yield [pr, h, fill, *q]


def native():
    rows = list(collect())
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(
        len(rows),
        sha256(data).hexdigest(),
        Counter(
            (
                h[7],
                t["peerFirstGateway"],
                t["version"],
                t["latestForeignCredit"],
                r["version"],
                e,
            )
            for p, h, fill, t, x, r, e in rows
        ),
        flush=True,
    )
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())


def audit():
    data = decompress(OUT.read_bytes())
    assert (
        sha256(data).hexdigest()
        == "735c34c164d7e9314fe24dea60697d878406825f3fce2c9616f35ba5f358bfe9"
    )
    observed = {}
    counts = Counter()
    for pr, h, fill, t, before, r, echo in json.loads(data):
        assert (
            t["version"] == 1
            and t["clock"]["credit"] == 1
            and t["latestForeignCredit"] == 0
        )
        assert t["owner"] == r["peer"] and r["owner"] == t["peer"]
        assert r["version"] == 10 and r["clock"]["credit"] == 1
        assert before is None
        mark = t["peerFirstGateway"]
        assert echo == mark
        ordinal = {0: 3, 1: 2, 7: 1}[mark]
        key = pr, tuple(h), tuple(fill)
        assert key not in observed
        observed[key] = ordinal
        counts[mark] += 1
    assert counts == {0: 24, 1: 24, 7: 24}
    used = Counter()
    for pr, h, pair, fill, m, _, _, raw, _ in D["cases"]():
        key = pr, tuple(h), fill
        b = bytes.fromhex(raw[7])
        assert b.index(2) + 1 == observed[key] == 3 - h[7]
        # No optional grant occurs before this direct comparison.
        assert m == 0 or m >= 64
        used[key] += 1
    assert len(used) == 72 and set(used.values()) == {5}
    print(
        "72 direct frames with their first echoes. All 360 working positions predicted.",
        counts,
    )


def read_order(book):
    """Only incoming vs outgoing and equality to the first payer are visible."""
    i = 0
    known = book[0]
    assert known >= 3
    signs = []
    for incoming, entries in groupby(book, lambda x: x >= 3):
        group = tuple(entries)
        if incoming:
            i += 1
            assert group.count(known) == 1
            if len(group) > 1:
                assert known in (group[0], group[-1])
                return i, known == group[0], tuple(signs)
        signs.append((incoming, len(group)))
    raise AssertionError("No shared intake")


def priorities():
    # Confirm the expanded first receipt carries no separate priority label.
    frame = {}
    for pr, h, fill, t, *_ in json.loads(decompress(OUT.read_bytes())):
        key = tuple(h), tuple(fill)
        assert frame.setdefault(key, t) == t
    assert len(frame) == 36
    totals = Counter()
    prefix = {}
    panel = D["S"]["D"]
    for pr, pair, h, k, _, _, tests in panel["records"]():
        for j, (raw, _) in enumerate(tests):
            b = bytes.fromhex(raw[4])
            step, guess, start = read_order(b)
            assert guess == pr and panel["P"]["slots"](pr)[23][b[0] - 3] == 40
            key = tuple(pair), tuple(h), k, j
            assert prefix.setdefault(key, (step, start)) == (step, start)
            totals[step] += 1
    assert len(prefix) == 1620
    assert totals == dict(enumerate((526, 602, 602, 674, 520, 306, 10), 2))
    print("First shared intake at 23", dict(sorted(totals.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native()
    audit()
    priorities()
