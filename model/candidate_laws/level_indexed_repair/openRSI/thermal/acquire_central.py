"""Fork one to four units at the four central homes on all 2,080 cleared reports."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
SKY, KEYS = BASE["SKY"], BASE["KEYS"]


MENU = tuple(
    g for n in range(1, 5) for g in combinations_with_replacement((21, 38, 10, 3), n)
)


def capture():
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    drives = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {
        tuple(r[:6]): (r, q[0]) for r, q in zip(panel["records"](), drives, strict=True)
    }
    raw = decompress((HERE / "cycles.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc"
    )
    singles = {tuple(key): x for key, x, _ in json.loads(raw)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten = int(idx[10])
        grants_here = [tuple(int(idx[u]) for u in g) for g in MENU]

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def suffix(b, cuts):
            assert b.settled and all(b.stock[u] == 1 for u in sites)
            return [b.words(u)[cuts[u] :].tobytes().hex() for u in sites]

        def admit(b, grants, cuts):
            advance_reserved(b, grants, reverse=reverse)
            for u, n in Counter(grants).items():
                assert b.funding_log[u, cuts[u]] == (n,)
            return suffix(b, cuts)

        begin = positions(bank)
        bank.advance(reverse=reverse)
        assert suffix(bank, begin) == saved[key][1] and not getattr(
            bank, "remaining", None
        )
        parent = reserve(bank, {ten: 1040})
        records = []
        for j in range(1040):
            cuts = positions(parent)
            panel = []
            for grants in grants_here:
                # The parent's future grants stay outside the working stocks.
                child = reserve(parent, grants)
                panel.append(admit(child, grants, cuts))
                assert child.remaining == {ten: 1040 - j}
            records.append(panel)
            if j % 200 == 0:
                print(key, reverse, j, flush=True)
            assert admit(parent, [ten], cuts) == singles[key][j]
        assert not parent.remaining
        assert all(bank.hand[u] == parent.hand[u] for u in sites)
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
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
    target = HERE / "central.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
