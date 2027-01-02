"""Interrupt four unknown exposures with known probes at 10."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire_parity.py"))
METER = run_path(str(HERE / "balance_meter.py"))
PAIRS = ((13, 9, 41, 20), (14, 8, 41, 20), (11, 13, 53, 15), (12, 12, 53, 15))


def capture():
    lib = run_path(str(BASE["SKY"] / "drives.py"))
    panel = lib["PANEL"]
    original = {tuple(r[:6]): r for r in panel["records"]()}
    saved = METER["histories"]()
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten = int(idx[10])

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def words(b, start):
            return [b.words(u)[start[u] :].tobytes().hex() for u in sites]

        def probes(b, n):
            replies = []
            for _ in range(n):
                cuts = positions(b)
                advance_reserved(b, [ten], reverse=reverse)
                assert b.settled and b.funding_log[ten, cuts[ten]][-1] == 1
                replies.append(words(b, cuts))
            return replies

        first = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and words(bank, first) == saved[key][0]
        prior = reserve(bank, {ten: 72})
        before = probes(prior, 72)
        cases = []
        for i, (a, b, c, d) in enumerate(PAIRS):
            for count in (40, 41) if i < 2 else (48, 49):
                grants = (a, b, c - count, d)
                funds = Counter(
                    {
                        int(idx[u]): v
                        for u, v in zip((21, 38, 10, 3), grants, strict=True)
                        if v
                    }
                )
                trial = reserve(prior, funds + Counter({ten: 72}))
                start = positions(trial)
                advance_reserved(trial, dict(funds), limit=1, reverse=reverse)
                assert not trial.settled and trial.remaining == {ten: 72}
                split = positions(trial)
                pos = [split[u] - start[u] for u in sites]
                assert any(pos)
                advance_reserved(trial, {ten: count}, reverse=reverse)
                assert trial.settled and trial.funding_log[ten, split[ten]][-1] == count
                pooled = words(trial, start)
                suffix = probes(trial, 72 - count)
                assert not trial.remaining
                cases.append([count, grants, pos, pooled, suffix])
        if reverse:
            assert results[key] == [before, cases]
        else:
            results[key] = [before, cases]
        print(key, "reverse", reverse, "trials", len(cases), flush=True)

    for row in lib["T"]["acquire"](
        jobs=BASE["KEYS"], orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == original[tuple(row[:6])]
    return [[key, *results[key]] for key in BASE["KEYS"]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "pooled.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
