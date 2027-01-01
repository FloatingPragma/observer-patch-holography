"""Native first-receipt experiment at W with the endpoint split withheld."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
X = A["X"]
U, B, W, D, E = range(5)
LIMITS = {5: 20, 76: 10}


def trials(row):
    sites = row["sites"]
    u, _, w, d, e = sites
    a, opening = A["apparatus"](row)
    q = 13 if e in row["doors"][U] else 15
    ceiling = LIMITS[w]
    runs = []
    for reverse in (False, True):
        base = X["Settlement"](opening).advance(reverse=reverse)
        assert base.settled
        primes = [base.words(v).tobytes() for v in sites]
        assert [v.hex() for v in primes] == row["prime"]
        records = []
        for m in (1, 2, 3, 4, 7):
            sources = {u: m * q, d: m * (28 - q)}
            for dose in range(ceiling + 1) if m <= 3 else (0, ceiling):
                bank = X["reserve"](base, {**sources, w: dose})
                X["advance_reserved"](bank, sources, limit=1, reverse=reverse)
                while bank.credit[w] == base.credit[w]:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=reverse)
                assert (
                    bank.credit[w] == base.credit[w] + 1
                    and bank.debit[w] == base.debit[w]
                )
                X["advance_reserved"](bank, {w: dose}, reverse=reverse)
                assert bank.settled and not bank.remaining
                assert bank.stock[a.sink] == 5 + 28 * m + dose
                actual = [
                    (j, int(pos), list(values))
                    for (j, pos), values in bank.funding_log.items()
                    if j == w
                ]
                assert actual == ([(w, len(primes[W]) + 1, [dose])] if dose else [])
                logs = []
                for v, old in zip(sites, primes, strict=True):
                    word = bank.words(v).tobytes()
                    assert bank.stock[v] == 1 and word.startswith(old)
                    logs.append(word[len(old) :].hex())
                records.append([m, dose, logs])
        runs.append(records)
    assert runs[0] == runs[1]
    return dict(sites=sites, priority=row["priority"], unit=[q, 28 - q], trials=runs[0])


def main():
    source = decompress((X["HERE"] / "books.json.gz").read_bytes())
    assert (
        sha256(source).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    runs = [
        trials(r)
        for r in json.loads(source)
        if len(r["sites"]) == 5 and r["sites"][W] in LIMITS
    ]
    assert len(runs) == 8
    data = (json.dumps(runs, sort_keys=True, separators=(",", ":")) + "\n").encode()
    dest = HERE / "observations.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(
        sum(len(r["trials"]) for r in runs),
        "native trials in both orders",
        sha256(data).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB observe.py [--record]")
    main()
