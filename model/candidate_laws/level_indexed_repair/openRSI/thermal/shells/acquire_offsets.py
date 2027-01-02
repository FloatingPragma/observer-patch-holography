"""Acquire the 21 short purchases in PREFIX_OFFSETS.md on the reference law."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "acquire_crossed.py"))
PLAN = "2a70e75004c9369762a0c08a38a230228af2fef2597b02df19a85978588ee1c0"


def forecast():
    text = (HERE / "PREFIX_OFFSETS.md").read_bytes().partition(b"\n## Results")[0]
    assert sha256(text.rstrip() + b"\n").hexdigest() == PLAN


def capture():
    forecast()
    base = run_path(str(HERE / "acquire_fronts.py"))
    for name, digest in base["PLAN"]["sha256"].items():
        assert sha256((SOURCE["LAW"] / name).read_bytes()).hexdigest() == digest
    sky = base["SKY"]
    lib = run_path(str(sky / "drives.py"))
    panel = lib["PANEL"]
    initial = json.loads(decompress((sky / "drives.json.gz").read_bytes()))
    saved = {
        tuple(r[:6]): (r, q[0])
        for r, q in zip(panel["records"](), initial, strict=True)
    }
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[u]) for u in lib["T"]["U"]]
        ends = [int(idx[u]) for u in (19, 40)]
        assert ends == [bank.a.bea, 0]

        def positions():
            return [int(bank.credit[i] + bank.debit[i]) for i in loc]

        def words(b, cut):
            return [
                b.words(u)[j:].tobytes().hex() for u, j in zip(loc, cut, strict=True)
            ]

        before = positions()
        bank.advance(reverse=reverse)
        assert bank.settled and words(bank, before) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        start = positions()
        lo = [int(bank.credit[i]) for i in ends]
        records = []
        for a in range(0, 521, 26):
            batch = {int(idx[u]): n for u, n in ((8, a), (23, 520 - a)) if n}
            b = reserve(bank, batch)
            advance_reserved(b, batch, reverse=reverse)
            assert b.settled and not b.remaining
            assert all(b.stock[u] == 1 and b.hand[u] == bank.hand[u] for u in loc)
            marks = [
                b.front[1 - i, lo[i] : int(b.credit[u])].tolist()
                for i, u in enumerate(ends)
            ]
            records.append([[0, 0, a, 520 - a], words(b, start), marks])
        print(key, reverse, len(records), flush=True)
        if reverse:
            assert results[key] == [key, lo, records]
        else:
            results[key] = [key, lo, records]

    for row in lib["T"]["acquire"](
        jobs=SOURCE["KEYS"],
        orders=panel["orders"],
        stop_at=panel["stop"],
        after=inspect,
    ):
        assert row == saved[tuple(row[:6])][0]
    return [results[key] for key in SOURCE["KEYS"]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Recording creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    path = HERE / "prefix_offsets.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(path.name, len(raw), sha256(raw).hexdigest())
