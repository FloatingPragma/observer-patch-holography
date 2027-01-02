"""Move a single admission across five local contact cuts at 10 on 1486."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SKY = HERE.parents[1] / "experiments/tidal_shape/registration/sky"
CUTS = (175, 176, 178, 179, 180)


def capture():
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {
        tuple(r[:6]): (r, q) for r, q in zip(rows, initial, strict=True) if r[2] == r[3]
    }
    keys = sorted(saved, key=lambda k: k[1:] != (0, 0, 0, 113, 118))
    assert len(keys) == 144
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]
        u = int(idx[10])
        assert loc[5] == u

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def new(b, cuts):
            return [
                b.words(i)[k:].tobytes().hex() for i, k in zip(loc, cuts, strict=True)
            ]

        cuts = positions(bank)
        bank.advance(reverse=reverse)
        old = saved[key][1]
        assert bank.settled and new(bank, cuts) == old[0]
        assert all(bank.stock[i] == 1 for i in loc)
        cuts = positions(bank)
        start = reserve(bank, {u: 103})
        advance_reserved(start, {u: 102}, limit=0, reverse=reverse)
        words = []

        def fund(record=True):
            child = reserve(start, {})
            at = positions(child)[5]
            advance_reserved(child, [u], reverse=reverse)
            assert child.settled and not child.remaining
            assert child.funding_log[u, at] == (1,)
            assert child.funding_log[u, cuts[5]] == (102,)
            assert all(child.stock[i] == 1 for i in loc)
            if record:
                words.append(new(child, cuts))
            return child

        for cut in CUTS:
            while positions(start)[5] < cuts[5] + cut:
                assert not start.settled
                advance_reserved(start, limit=1, reverse=reverse)
            assert positions(start)[5] == cuts[5] + cut
            immediate = fund()
        later = []
        while not start.settled:
            advance_reserved(start, limit=1, reverse=reverse)
            assert positions(start)[5] == cuts[5] + 180
            later.append(new(fund(False), cuts))
        assert new(start, cuts) == old[2]
        cleared = fund()
        assert immediate.funding_log == cleared.funding_log
        from engine import FIELDS

        assert len(later) == 7
        for field in FIELDS:
            if field not in ("tape", "progress"):
                assert (getattr(immediate, field) == getattr(cleared, field)).all(), (
                    field
                )
        assert immediate.progress[1] == cleared.progress[1] == 2
        assert cleared.progress[0] == immediate.progress[0] + 6
        assert later == [words[-2]] + [words[-1]] * (len(later) - 1), (
            len(later),
            [words.index(w) if w in words else -1 for w in later],
        )
        if key[1:] == (0, 0, 0, 113, 118):
            print("after 180", key, len(later), flush=True)
        for i in loc:
            if key[1:] == (0, 0, 0, 113, 118):
                assert (list(immediate.journal(i)) == list(cleared.journal(i))) == (
                    i != idx[3]
                )
        if reverse:
            assert words == results[key]
        else:
            results[key] = words
            if len(results) in (1, 2, 48, 96, 144):
                print(len(results), key, flush=True)

    for row in lib["T"]["acquire"](
        jobs=keys, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, results[key]] for key in keys]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "last_unit.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
