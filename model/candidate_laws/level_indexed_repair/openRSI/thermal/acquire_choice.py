"""Two late choices of the first payer, from the same cleared preparation."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
CYCLES = "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc"


def capture():
    lib = run_path(str(BASE["SKY"] / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((BASE["SKY"] / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    raw = decompress((HERE / "cycles.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == CYCLES
    cycles = {tuple(k): s for k, s, _ in json.loads(raw)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def new(b, cuts):
            return [
                b.words(u)[k:].tobytes().hex() for u, k in zip(loc, cuts, strict=True)
            ]

        cuts = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and new(bank, cuts) == saved[key][1]
        ten = int(idx[10])
        reports = []
        for n, donors in [((8, 9)[key[3]], (10, 23)), ((16, 14)[key[3]], (19, 10))]:
            common = reserve(bank, [ten] * n + [int(idx[u]) for u in donors])
            for j in range(n):
                cuts = positions(common)
                advance_reserved(common, [ten], reverse=reverse)
                assert common.settled and new(common, cuts) == cycles[key][j]
            assert all(common.stock[u] == 1 for u in loc)
            start = positions(common)
            arms = []
            for first, second in [donors, donors[::-1]]:
                child = reserve(common, {})
                payer, other = int(idx[first]), int(idx[second])
                advance_reserved(child, [payer], limit=0, reverse=reverse)
                if n > 10:
                    for _ in range(2):
                        advance_reserved(child, limit=1, reverse=reverse)
                        if positions(child) != start:
                            break
                    assert sum(positions(child)) - sum(start) == 2
                else:
                    advance_reserved(child, reverse=reverse)
                    assert child.settled
                prefix = new(child, start)
                advance_reserved(child, [other], reverse=reverse)
                assert child.settled and not child.remaining
                assert all(child.stock[u] == 1 for u in loc)
                arms.append([prefix, new(child, start)])
            reports.append([n, arms])
        if reverse:
            assert reports == results[key]
        else:
            results[key] = reports
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=BASE["KEYS"], orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[k, *results[k]] for k in BASE["KEYS"]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "payer_choice.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
