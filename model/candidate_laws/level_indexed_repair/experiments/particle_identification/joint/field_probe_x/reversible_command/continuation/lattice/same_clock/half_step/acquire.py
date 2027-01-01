"""Two mounted 14-credit tours with correlated d,e but uniform marginals."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "run_later.py"))
FIX = BASE["FIX"]
TABLE = ((3, 4, 4, 1), (4, 3, 3, 2), (4, 3, 3, 2), (1, 2, 2, 7))


def tour():
    """One visit to each start and adjacent pair of numbered tickets."""
    words = [
        w
        for w, row in zip(BASE["WORDS"], sum(TABLE, ()), strict=True)
        for _ in range(row)
    ]
    assert len(words) == 48
    tickets = range(len(words))
    starts = [x for x in FIX["TEST"]["STATES"] if FIX["readied"](x)]
    edges = {key: list(reversed(tickets)) for key in product(starts, tickets)}
    todo = [(BASE["BEGIN"], 0)]
    path = []
    while todo:
        s, i = todo[-1]
        if edges[s, i]:
            w = words[i]
            t = FIX["apply"](s, w + w[1])
            t = FIX["apply"](t, FIX["correction"](t))
            todo.append((t, edges[s, i].pop()))
        else:
            path.append(todo.pop())
    assert len(path) == 20737 and path[0] == path[-1] == (BASE["BEGIN"], 0)
    assert not any(edges.values())
    return [words[i] for _, i in reversed(path)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    path = HERE / "books.json.gz"
    raw = BASE["pack"](tour())
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
