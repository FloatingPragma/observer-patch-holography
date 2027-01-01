"""Measure joint opening grants on copies of the two primed extensions."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
X = run_path(
    str(HERE.parents[2] / "experiments/tidal_shape/reply_area/extension/acquire.py")
)
np = X["np"]
DOSES = ((18, 54), (54, 18), (72, 72), (71, 71), (17, 54), (18, 53))


def apparatus(row):
    # Use the identical registered contact reduction, not a rewire after priming.
    orig = X["prepare"](row["level"], seed=1477, reverse_priority=row["priority"])
    sites = row["sites"]
    assert orig.active[sites].all()
    active = np.zeros_like(orig.active)
    active[sites] = True
    near = np.full_like(orig.near, orig.sink)
    incoming = np.full_like(orig.priority, -1)
    for v in sites:
        near[v] = [u if active[u] else orig.sink for u in orig.near[v]]
        links = [u for u in orig.priority[v] if u >= 0 and active[u]]
        incoming[v, : len(links)] = links
    assert near[sites].tolist() == row["doors"]
    assert incoming[sites].tolist() == row["incoming"]
    assert orig.hand[sites].tolist() == row["first"]
    assert [orig.address(i) for i in sites] == row["addresses"]
    opening = replace(
        orig,
        active=active,
        near=near,
        priority=incoming,
        mask=np.zeros_like(orig.mask),
        stock=2 * active.astype(np.int32),
    )
    return orig, opening


def runs(row):
    orig, opening = apparatus(row)
    sites = row["sites"]
    result = []
    for reverse in (False, True):
        base = X["Settlement"](opening).advance(reverse=reverse)
        assert base.settled and base.stock[orig.sink] == 5
        prices = [base.words(i).tobytes() for i in sites]
        assert [v.hex() for v in prices] == row["prime"]
        trials = []
        for u, d in DOSES:
            funds = {sites[0]: u, sites[3]: d}
            bank = X["reserve"](base, funds)
            X["advance_reserved"](bank, funds, reverse=reverse)
            assert bank.settled and not bank.remaining
            assert bank.stock[orig.sink] == 5 + u + d
            books = []
            for i, prime in zip(sites, prices, strict=True):
                word = bank.words(i).tobytes()
                assert word.startswith(prime) and bank.stock[i] == 1
                books.append(word[len(prime) :].hex())
            trials.append([u, d, books])
        result.append(trials)
    assert result[0] == result[1]
    return dict(sites=sites, priority=row["priority"], trials=result[0])


def main():
    raw = decompress((X["HERE"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    records = [runs(r) for r in json.loads(raw) if len(r["sites"]) == 5]
    assert len(records) == 24
    data = (json.dumps(records, sort_keys=True, separators=(",", ":")) + "\n").encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(len(records) * len(DOSES), "experiments", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    main()
