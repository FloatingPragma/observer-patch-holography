"""W’s probe and four separate responses on copies of cleared purchases."""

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


def run(row, short):
    a, opening = A["apparatus"](row)
    sites = row["sites"]
    j = D if sites[E] in row["doors"][U] else U
    if short:
        j = D - j
    buyer = sites[j]
    w = sites[W]
    orders = []
    for reverse in (False, True):
        base = X["Settlement"](opening).advance(reverse=reverse)
        assert base.settled

        def logs(bank, prefix):
            result = []
            for v, old in zip(sites, prefix, strict=True):
                word = bank.words(v).tobytes()
                assert word.startswith(old) and bank.stock[v] == 1
                result.append(word[len(old) :].hex())
            return result

        assert logs(base, [b""] * 5) == row["prime"]
        prime = [bytes.fromhex(v) for v in row["prime"]]
        train = X["reserve"](base, {buyer: 144})
        data = []
        for k in range(144):
            assert train.settled and train.stock[a.sink] == 5 + k
            prefix = [train.words(v).tobytes() for v in sites]
            if not short or k < 48:
                grants = [(W, 27), (U, 1), (B, 1), (W, 1), (D, 1)]
                if k == 34 and w == 5 and not short:
                    grants.append((W, 26))
                for who, price in grants:
                    extra = {sites[who]: price}
                    trial = X["reserve"](train, extra)
                    X["advance_reserved"](trial, extra, reverse=reverse)
                    assert trial.settled and trial.stock[a.sink] == 5 + k + price
                    assert trial.remaining == train.remaining
                    data.append([k, who, price, logs(trial, prefix)])
            X["advance_reserved"](train, {buyer: 1}, reverse=reverse)
        assert train.settled and not train.remaining
        assert logs(train, prime) == row["trains"][int(j == D)]
        orders.append(data)
    assert orders[0] == orders[1]
    return dict(sites=sites, priority=row["priority"], buyer=j, trials=orders[0])


def main():
    raw = decompress((X["HERE"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    rows = [
        run(row, short)
        for row in json.loads(raw)
        if len(row["sites"]) == 5
        for short in (False, True)
    ]
    assert len(rows) == 48
    data = (json.dumps(rows, sort_keys=True, separators=(",", ":")) + "\n").encode()
    dest = HERE / "tour.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(
        sum(len(row["trials"]) for row in rows),
        "purchases per traversal",
        sha256(data).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB tour.py [--record]")
    main()
