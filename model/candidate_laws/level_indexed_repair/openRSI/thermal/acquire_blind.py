"""Two windows on one unprobed 1486 continuation."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
KEYS, SKY = BASE["KEYS"], BASE["SKY"]
FIRST = (21, 38, 10, 3)
MIDDLE = (21, 21)
LAST = (21, 21, 10, 3)


def preparation(command):
    return (21,) * 9 + ((10, 3) if command else (3, 3))


def capture():
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {
        tuple(r[:6]): (r, q[0])
        for r, q in zip(panel["records"](), initial, strict=True)
    }
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]

        def cuts(b):
            return {u: int(b.debit[u] + b.credit[u]) for u in sites}

        def words(b, start):
            assert b.settled and all(b.stock[u] == 1 for u in sites)
            return [b.words(u)[start[u] :].tobytes().hex() for u in sites]

        pos = cuts(bank)
        bank.advance(reverse=reverse)
        assert words(bank, pos) == saved[key][1]
        grants = preparation(key[3]) + FIRST + MIDDLE + LAST
        sites_to_pay = [int(idx[u]) for u in grants]
        child = reserve(bank, Counter(sites_to_pay))
        out = []
        for z in sites_to_pay:
            start = cuts(child)
            advance_reserved(child, [z], reverse=reverse)
            assert child.funding_log[z, start[z]] == (1,)
            out.append(words(child, start))
        assert not child.remaining
        if reverse:
            assert out == results[key]
        else:
            results[key] = out
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "blind.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
