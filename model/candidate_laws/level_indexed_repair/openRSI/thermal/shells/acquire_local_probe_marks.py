"""Independently pause the same native preparations at interior intakes."""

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
        original = run_path(str(HERE / "local_probe.py"))["read"]()[int(key[0])]
        assert tuple(original[0]) == key and original[1] == opening
        records = []
        sites = [int(idx[u]) for u in (38, 21, 8, 3, 10)]
        for menu, _, signed, marks in original[2:]:
            n, end, prior, wait, extra = menu
            amount = 1 if prior > 0 else 2
            if n != 40 or end != 33 or wait not in (0, 2) or extra != [40] * amount:
                continue
            base = [int(idx[21])] * 40 + [int(idx[38])] * 40
            additions = {0: base, 33 + wait: [ends[1]] * amount}
            if prior > 0:
                additions[prior] = [ends[1]]
            trial = reserve(bank, sum(additions.values(), []))
            out = [[] for _ in sites]
            for step in range(300):
                initial_credit = trial.credit[sites].copy()
                advance_reserved(
                    trial, additions.get(step, []), limit=1, reverse=reverse
                )
                for j, u in enumerate(sites):
                    if trial.credit[u] > initial_credit[j]:
                        pos = (
                            int(trial.debit[u] + trial.credit[u]) - start[loc.index(u)]
                        )
                        out[j].append([pos, *trial.known[u, ::-1].tolist()])
                if trial.settled:
                    break
            assert trial.settled and not trial.remaining
            assert words(trial, start) == signed
            assert [
                trial.front[1 - i, lo[i] : int(trial.credit[u])].tolist()
                for i, u in enumerate(ends)
            ] == marks
            records.append([menu, out])
        assert len(records) == 12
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
    target = HERE / "local_probe_marks.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
