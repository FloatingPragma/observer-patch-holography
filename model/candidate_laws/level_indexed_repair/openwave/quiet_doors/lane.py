"""Recover the settled grant response without releasing a solitary unit."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def selections(books):
    for lane in (0, 1):
        sites = range(lane, 38, 2)
        cells = {
            seed: {(i, ((rows[i][-1] & 7) + 1) % 3) for i in sites}
            for seed, rows in books.items()
            if seed != 5007
        }
        unseen = {(i, d) for i in sites for d in range(3)}
        while unseen:
            used = min(cells, key=lambda seed: (-len(unseen & cells[seed]), seed))
            assert unseen & cells[used]
            unseen -= cells[used]
            yield lane, used


def record():
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, prepare
    from continuation import reserve, advance_reserved

    pre = HERE.parent / "charge/junctions/return_probe/held/calibration.json.gz"
    rows = json.loads(decompress(pre.read_bytes()))["openings"]
    rows += json.loads(decompress((HERE / "continued.json.gz").read_bytes()))
    books = {
        r["seed"]: [bytes.fromhex(s) for s in r["books"]]
        for r in rows
        if not r.get("reverse")
    }
    for lane, seed in selections(books):
        grants = dict.fromkeys(range(lane, 38, 2), 1)
        both = []
        for reverse in (False, True):
            parent = Settlement(
                prepare(0, placement=1, seed=seed, stock=4, reverse_priority=False)
            ).advance(reverse=reverse)
            assert parent.settled
            assert books[seed] == [parent.words(i).tobytes() for i in range(38)]
            child = reserve(parent, grants)
            advance_reserved(child, grants, reverse=reverse)
            assert child.settled and not child.remaining
            assert child.funding_log == {(i, len(books[seed][i])): (1,) for i in grants}
            seen = []
            for i, prefix in enumerate(books[seed]):
                w = child.words(i).tobytes()
                assert w.startswith(prefix)
                seen.append(w[len(prefix) :].hex())
            both.append(seen)
        assert both[0] == both[1]
        yield dict(seed=seed, lane=lane, books=both[0])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    data = list(record())
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    print([(r["lane"], r["seed"]) for r in data], sha256(raw).hexdigest())
    path = HERE / "lane.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
