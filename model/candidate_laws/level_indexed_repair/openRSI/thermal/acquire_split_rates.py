"""One joint release and both orders of two cleared releases at equal total work."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
KEYS, SKY = BASE["KEYS"], BASE["SKY"]
PROBES = 72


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
        ten = int(idx[10])

        def cuts(b):
            return {u: int(b.debit[u] + b.credit[u]) for u in sites}

        def words(b, start):
            assert b.settled and all(b.stock[u] == 1 for u in sites)
            return [b.words(u)[start[u] :].tobytes().hex() for u in sites]

        def probes(b):
            records = []
            for _ in range(PROBES):
                start = cuts(b)
                advance_reserved(b, [ten], reverse=reverse)
                assert b.funding_log[ten, start[ten]][-1] == 1
                records.append(words(b, start))
            return records

        pos = cuts(bank)
        bank.advance(reverse=reverse)
        assert words(bank, pos) == saved[key][1]
        parent = reserve(bank, {ten: PROBES})
        before = probes(parent)
        assert not parent.remaining
        exposures = []
        three = int(idx[3])
        ends = []
        for launches in (
            ({ten: 104, three: 104},),
            ({three: 104}, {ten: 104}),
            ({ten: 104}, {three: 104}),
        ):
            child = reserve(parent, {ten: 104, three: 104})
            start = cuts(child)
            for admission in launches:
                advance_reserved(child, admission, reverse=reverse)
                assert child.settled
            assert not child.remaining
            exposures.append(words(child, start))
            ends.append([int(child.hand[u]) for u in sites])
        assert ends[0] == ends[1] == ends[2]
        out = [before, exposures]
        if reverse:
            assert out == results[key]
        else:
            results[key] = out
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "split_rates.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
