"""Read four updates at 23 and 40 under the grants in LOCAL_PROBE_PLAN.md."""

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
        observers = [int(idx[u]) for u in (23, 40)]

        def observe(trial):
            cuts = [i - j for i, j in zip(positions(trial), start, strict=True)]
            return [cuts, trial.known[observers, ::-1].tolist()]

        def experiment(n, end, prior, wait, extra):
            def ids(menu):
                return [int(idx[u]) for u in menu]

            base = [21] * n + [38] * n + ([10] if prior == 0 else [])
            trial = reserve(bank, ids(base + ([40] if prior > 0 else []) + extra))
            if prior > 0:
                advance_reserved(trial, ids(base), limit=prior, reverse=reverse)
                advance_reserved(trial, ids([40]), limit=end - prior, reverse=reverse)
            else:
                advance_reserved(trial, ids(base), limit=end, reverse=reverse)
            readings = [observe(trial)]
            for i in range(3):
                grants = ids(extra) if i == wait else []
                if grants:
                    cut = positions(trial)
                advance_reserved(trial, grants, limit=1, reverse=reverse)
                for u in set(grants):
                    assert trial.funding_log[u, cut[loc.index(u)]] == (grants.count(u),)
                readings.append(observe(trial))
            assert int(trial.progress[0] - bank.progress[0]) == end + 3
            advance_reserved(trial, reverse=reverse)
            assert trial.settled and not trial.remaining
            assert all(trial.stock[u] == 1 for u in loc)
            marks = [
                trial.front[1 - i, lo[i] : int(trial.credit[u])].tolist()
                for i, u in enumerate(ends)
            ]
            return [[n, end, prior, wait, extra], readings, words(trial, start), marks]

        records = [opening]
        for n in (40, 60):
            for end, priors in ((21, (-1, 0)), (33, (-1, 25, 26, 27, 28, 29))):
                for prior in priors:
                    pulse = [40] * (1 if prior > 0 else 2)
                    for wait, extra in (
                        (0, []),
                        (0, [40]),
                        (0, [40, 40]),
                        (1, pulse),
                        (2, pulse),
                        (0, [21, 38] * 3),
                        (0, [19, 8, 21, 38] * 3),
                    ):
                        records.append(experiment(n, end, prior, wait, extra))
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
    target = HERE / "local_probe.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
