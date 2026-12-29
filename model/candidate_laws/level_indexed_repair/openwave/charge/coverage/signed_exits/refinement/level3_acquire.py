"""Acquire paid Level 3 books and generate an integer Dirichlet certificate."""

import argparse
import gzip
import json
from math import lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

CHECK = run_path(str(HERE / "level3_read.py"))


def certificate(roster, sink):
    homes = sorted(u // 2 for u in roster if u % 2 == 0)
    ix = {u: k for k, u in enumerate(homes)}
    matrix = fmpz_mat(len(homes), len(homes))
    boundary = fmpz_mat(len(homes), 1)
    for k, i in enumerate(homes):
        matrix[k, k] = 3
        for v in roster[2 * i][0]:
            if v == sink:
                boundary[k, 0] += 1
            else:
                matrix[k, ix[v // 2]] += 1
    solution = matrix.solve(boundary)
    d = lcm(*(int(solution[k, 0].denominator) for k in range(len(homes))))
    nums = {i: int(solution[k, 0] * d) for k, i in enumerate(homes)}
    return d, nums


def collect():
    a = prepare(3, placement=36, seed=5007, stock=4)
    bank = Settlement(a).advance()
    assert bank.settled and a.names == list(range(1280))
    roster = {
        u: [a.near[u].tolist(), a.priority[u].tolist()]
        for u in range(a.sink)
        if a.active[u]
    }
    books = {u: bank.words(u).tobytes() for u in roster}
    counts = {u: CHECK["local"](book, None)[0] for u, book in books.items()}
    CHECK["match"](books, roster)
    single = {}
    for u in (0, 2):
        b = reserve(bank, {u: 1})
        advance_reserved(b, {u: 1})
        assert b.settled and b.funding_log[u, len(books[u])] == (1,)
        words = {v: b.words(v)[len(books[v]) :].tobytes().hex() for v in roster}
        single[u] = {
            "words": {v: w for v, w in words.items() if w},
            "clock": [len(books[u]), int(bank.credit[u]), int(b.credit[u])],
        }
    d, nums = certificate(roster, a.sink)
    return {
        "opening": [a.level, a.placement, a.seed, 4],
        "physicalHomeRange": [a.names[0], a.names[-1]],
        "sourceHomes": [u // 2 for u in a.sources],
        "roster": roster,
        "counts": counts,
        "prefix": {
            u: CHECK["compact"](word, roster[u]).hex() for u, word in books.items()
        },
        "denominator": d,
        "evenNumerators": nums,
        "single": single,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    archive = HERE / "level3.json.gz"
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if args.record and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Native Level 3 contacts, two paid releases and exact certificate reproduced."
    )
