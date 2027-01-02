"""Admit one unit at 40 at different cuts of the same purchase."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_warning.py"))


def capture():
    for name, digest in A["PLAN"]["sha256"].items():
        assert sha256((A["LAW"] / name).read_bytes()).hexdigest() == digest, name
    sky = A["SKY"]
    lib = run_path(str(sky / "drives.py"))
    rows = lib["PANEL"]["records"]()
    initial = json.loads(decompress((sky / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]
        ends = [int(idx[u]) for u in (19, 40)]
        assert ends == [bank.a.bea, 0]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def words(b, start):
            return [
                b.words(u)[k:].tobytes().hex() for u, k in zip(loc, start, strict=True)
            ]

        before = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and words(bank, before) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        start = positions(bank)
        lo = [int(bank.credit[i]) for i in ends]
        opening = [
            lo,
            bank.known[loc, ::-1].tolist(),
            bank.hand[loc].tolist(),
            int(bank.progress[0]) % 2,
            [int(u) % 2 for u in loc],
        ]
        records = [opening]
        for n in (40, 60):
            main = {int(idx[u]): n for u in (21, 38)}
            for cut in range(24, 31):
                trial = reserve(bank, {**main, ends[1]: 1})
                advance_reserved(trial, main, limit=cut, reverse=reverse)
                assert int(trial.progress[0] - bank.progress[0]) == cut
                positions_at_cut = positions(trial)
                prefix = [i - j for i, j in zip(positions_at_cut, start, strict=True)]
                advance_reserved(trial, [ends[1]], reverse=reverse)
                assert trial.funding_log[ends[1], positions_at_cut[-1]] == (1,)
                assert trial.settled and not trial.remaining
                assert all(trial.stock[u] == 1 for u in loc)
                marks = [
                    trial.front[1 - i, lo[i] : int(trial.credit[u])].tolist()
                    for i, u in enumerate(ends)
                ]
                records.append([n, cut, prefix, words(trial, start), marks])
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
        print(key, "reverse traversal", reverse, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=A["KEYS"],
        orders=lib["PANEL"]["orders"],
        stop_at=lib["PANEL"]["stop"],
        after=inspect,
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in A["KEYS"]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "external.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
