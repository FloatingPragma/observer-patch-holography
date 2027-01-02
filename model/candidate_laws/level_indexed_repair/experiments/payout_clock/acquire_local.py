"""Native single-grant audit. Store both selected books and all Level 4 prefix matches."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CASES = (
    (4, 5181, 5541, 5357, 5521, 2, 1031, 917),
    (3, 1734, 575, 1548, 1678, 1, 1216, 638),
    (202, 3576, 3413, 2693, 3033, 0, 353, 423),
)
PREFIX = ((5358, 5368, 5290), (5616, 5160, 5526))


def capture(level, x, y, a, b, *_):
    import numpy as np
    sys.path.insert(0, str(HERE.parents[1]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    def payers(bank, u):
        row = bank.words(u) & 7
        return tuple(bank.a.priority[u, row[row >= 3][:3] - 3])

    rows = {}
    for rev in (False, True):
        start = prepare(level, 0, seed=1477, stock=1, reverse_priority=rev)
        active = np.flatnonzero(start.active).tolist()
        for reverse in (False, True):
            clean = Settlement(start).advance(reverse=reverse)
            assert clean.settled and not len(clean.tape)
            first = not (reverse or rev)
            # Every grant on Level 4 runs natively. Repeat all retained
            # grants with both priorities and both traversal orders.
            grants = active if level == 4 else [x, y]
            for u in grants if first else sorted(rows):
                bank = reserve(clean, [u])
                advance_reserved(bank, [u], reverse=reverse)
                assert bank.settled and not bank.remaining
                if level == 4 and (payers(bank, a), payers(bank, b)) != PREFIX:
                    assert first and u not in (x, y)
                    continue
                touched = np.flatnonzero(bank.credit + bank.debit).tolist()
                assert start.sink not in touched
                assert not set(touched).intersection([0, start.bea, *start.sources])
                assert not bank.page.any() and not bank.known.any()
                books = []
                for v in touched:
                    words = bank.words(v).copy()
                    assert not (words >> 3).any()
                    if rev:
                        # Re-encode incoming slots by payer in ascending order.
                        incoming = words >= 3
                        size = int((start.priority[v] >= 0).sum())
                        words[incoming] = 5 + size - words[incoming]
                    books.append([v, words.tobytes().hex()])
                if first:
                    rows[u] = books
                else:
                    assert books == rows[u]
            print(level, rev, reverse, len(rows), flush=True)
    assert x in rows and y in rows
    header = [[u, *map(int, start.near[u]), int(start.hand[u])] for u in active]
    return [level, start.sink, [0, start.bea, *start.sources], header, sorted(rows.items())]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    data = json.dumps([capture(*case) for case in CASES], separators=(",", ":")).encode()
    file = HERE / "local.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
