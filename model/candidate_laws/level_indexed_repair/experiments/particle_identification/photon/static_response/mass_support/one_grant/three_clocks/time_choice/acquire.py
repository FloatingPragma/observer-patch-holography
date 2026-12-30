"""Buy six pilot trains, with one early or late admission on a restored ring."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
S, SERVICE = LAB["S"], LAB["SERVICE"]
ALL = tuple(range(6))
ROUNDS = 28


def acquire(level, width):
    mesh, names, loc, chart, offsets, hands, ring, rim, motors = LAB["apparatus"](
        level, width, ALL
    )
    beat = [m for m in motors for _ in range(3)]
    funding = {m: 3 * ROUNDS for m in motors}
    pages = {}
    books = {}

    def register(b):
        words = tuple(b.words(u).tobytes().hex() for u in loc)
        assert sum(map(len, words)) == 2 * int((b.credit + b.debit).sum())
        ids = tuple(pages.setdefault(w, len(pages)) for w in words)
        return books.setdefault(ids, len(books))

    def trial(cold, after, source):
        grant = {} if source is None else {ring[source]: 1}
        b = S.reserve(cold, {**funding, **grant})
        S.advance_reserved(b, funding, limit=0)
        assert SERVICE["mounted"](b, beat * after) == 0
        assert all(b.credit[c] == after for c in rim)
        assert not (b.debit[ring] + b.credit[ring]).any()
        if grant:
            S.advance_reserved(b, grant, limit=0)
        left = ROUNDS - after
        while left:
            active = [u for u in ring if b.stock[u] > 1]
            if not active:
                break
            assert len(active) == 1
            assert SERVICE["mounted"](b, beat + active) == 0
            left -= 1
        assert all(b.stock[u] == 1 for u in ring)
        if left:
            assert SERVICE["mounted"](b, beat * left) == 0
        assert not b.remaining and all(b.stock[m] == 1 for m in motors)
        return register(b)

    cases = []
    for h in product(range(3), repeat=6):
        if not LAB["SINGLE"]["rooted"](h):
            continue
        hands[ring] = [(a + b) % 3 for a, b in zip(h, offsets, strict=True)]
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        if not cases:
            blank = trial(cold, 1, None)
        cases.append(
            {
                "early": [trial(cold, 1, s) for s in ALL],
                "late": [trial(cold, 13, s) for s in ALL],
                "control": trial(cold, 14, 0),
            }
        )
    assert len(cases) == 320
    return dict(
        names=names,
        chart=chart,
        cases=cases,
        blank=blank,
        books=list(books),
        pages=list(pages),
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 202):
        data = acquire(level, 4)
        if level == 202:
            assert data == acquire(202, 6)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"level{level}.json.gz"
        if sys.argv[1:]:
            with target.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(f"Level {level}: 4,160 launches and one blank per mounting.", flush=True)
