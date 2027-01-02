"""Delay a single admission decision until after payment 114 at 10."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE / "acquire_parity.py"))
METER = run_path(str(HERE / "balance_meter.py"))


def capture():
    lib = run_path(str(FIRST["SKY"] / "drives.py"))
    panel = lib["PANEL"]
    saved = METER["histories"]()
    jobs = FIRST["KEYS"][1:]
    original = {tuple(r[:6]): r for r in panel["records"]()}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten = int(idx[10])

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def words(b, start):
            return [b.words(u)[start[u] :].tobytes().hex() for u in sites]

        opening = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and words(bank, opening) == saved[key][0]
        start = positions(bank)
        parent = reserve(bank, {ten: 103})
        advance_reserved(parent, {ten: 66}, limit=0, reverse=reverse)
        assert parent.funding_log[ten, start[ten]][-1] == 66
        while positions(parent)[ten] - start[ten] < 114:
            assert not parent.settled
            advance_reserved(parent, limit=1, reverse=reverse)
        marks = [positions(parent)[u] - start[u] for u in sites]
        assert marks[5] == 114 and int(parent.stock[ten]) == 1
        print("Stop", marks, flush=True)
        prefix = words(parent, start)
        archive = METER["T"]["load"](HERE / "all_balances.json.gz", METER["ALL"])
        source = {j: (p, x, y) for d, j, p, x, y in archive[1][1] if d == 0}
        cases = []
        for n in range(38):
            trial = reserve(parent, {})
            if n:
                advance_reserved(trial, {ten: n}, limit=0, reverse=reverse)
                assert trial.funding_log[ten, start[ten] + 114][-1] == n
            if n == 37:
                # Compare both post-admission stops against the independent meter.
                for j in (114, 117):
                    while positions(trial)[ten] - start[ten] < j:
                        assert not trial.settled
                        advance_reserved(trial, limit=1, reverse=reverse)
                    check = positions(trial)
                    p, x, y = source[j]
                    assert [check[u] - start[u] for u in sites] == p
                    assert int(trial.stock[ten]) == (38 if j == 114 else 35)
                    probe = reserve(trial, {ten: 1})
                    advance_reserved(probe, reverse=reverse)
                    assert probe.settled and words(probe, check) == x
                    final = positions(probe)
                    advance_reserved(probe, {ten: 1}, reverse=reverse)
                    assert probe.settled and words(probe, final) == y
            advance_reserved(trial, reverse=reverse)
            assert trial.settled and trial.remaining == (
                {ten: 37 - n} if n < 37 else {}
            )
            through = words(trial, start)
            assert all(s.startswith(t) for s, t in zip(through, prefix, strict=True))
            # A late control gives the remainder only after this clearance.
            if n < 37:
                mark = positions(trial)[ten]
                advance_reserved(trial, {ten: 37 - n}, reverse=reverse)
                assert trial.funding_log[ten, mark][-1] == 37 - n
            assert not trial.remaining and trial.settled
            cases.append([n, through, words(trial, start)])
        if reverse:
            assert results[key] == [marks, cases]
        else:
            results[key] = [marks, cases]
        print(key, "reverse", reverse, "trials", len(cases), flush=True)

    for row in lib["T"]["acquire"](
        jobs=jobs, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == original[tuple(row[:6])]
    return [[key, *results[key]] for key in jobs]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / "delay_trials.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
