"""Unlabelled central doses between two continuous 72-question tests on 1486."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
KEYS, SKY = BASE["KEYS"], BASE["SKY"]
DONORS = (21, 38, 10, 3)
DOSES = tuple(product(range(2), repeat=4)) + (
    (3, 0, 1, 0),
    (0, 1, 0, 3),
    (0, 9, 9, 0),
    (4, 0, 0, 4),
    (0, 0, 104, 0),
    (0, 0, 0, 104),
    (104, 0, 0, 0),
    (0, 104, 0, 0),
    (26, 26, 26, 26),
    (37, 19, 17, 31),
    (19, 0, 2, 1),
    (0, 18, 57, 4),
    (1, 1, 1, 97),
    (5, 0, 0, 36),
    (4, 7, 13, 21),
    (3, 2, 50, 2),
)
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
        for dose in DOSES:
            batch = [
                int(idx[u]) for u, n in zip(DONORS, dose, strict=True) for _ in range(n)
            ]
            records = []
            for mode in (-1, 2, 0):
                # Joint, interrupt after two committed half-visits, or two clearances.
                child = reserve(parent, Counter(batch + [ten] * PROBES))
                start = cuts(child)
                left = batch[::2]
                right = batch[1::2]
                if mode == -1:
                    advance_reserved(child, batch, reverse=reverse)
                else:
                    advance_reserved(child, left, limit=mode or -1, reverse=reverse)
                    advance_reserved(child, right, reverse=reverse)
                assert child.remaining == {ten: PROBES}
                records.append([words(child, start), probes(child)])
                assert not child.remaining
            exposures.append(records)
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
    target = HERE / "profiles.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
