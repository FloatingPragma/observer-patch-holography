"""Check a passive X report on J's third receipt with the native engine."""

from dataclasses import replace
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
J, X = A["J"], A["X"]


# As in peer/acquire.py, here with the detector placement as the opening.
def register(base, ids, *, readers):
    """Move both lanes of the first reader's home. Priorities remain physical."""
    first, second = readers
    i = ids[first]
    assert i and i % 2 == 0 and ids[second] % 2 == 1
    assert base.address(i) == [str(first // 2), 0]
    assert base.address(ids[second]) == [str(second // 2), 1]
    order = np.arange(base.sink + 1, dtype=np.int32)
    order[[0, 1, i, i + 1]] = [i, i + 1, 0, 1]
    names = base.names.copy()
    names[0], names[i // 2] = names[i // 2], names[0]
    p = base.priority[order]
    opening = replace(
        base,
        names=names,
        near=order[base.near[order]],
        priority=np.where(p < 0, p, order[p]),
        hand=base.hand[order],
        stock=base.stock[order],
        mask=base.mask[order],
        active=base.active[order],
        sources=[int(order[x]) for x in base.sources],
        bea=int(order[ids[second]]),
    )
    mapped = {u: int(order[x]) for u, x in ids.items()}
    assert mapped[first] == 0 and mapped[second] == opening.bea
    assert all(
        opening.address(mapped[u]) == base.address(x)
        for u, x in ids.items()
        if x < base.sink
    )
    return opening, mapped


def trial(width, sense):
    books = json.loads(decompress((HERE / f"books{width}.json.gz").read_bytes()))
    quiet, ids, cells = A["mount"](width, sense)
    a, ids = register(quiet.a, ids, readers=(J, X))
    physical = {i: h for h, i in ids.items()}
    b = A["A"]["Settlement"](a).advance()
    assert b.settled and not b.credit.any()
    layout = b, ids, cells
    seen = {}
    for tag, cfg, turn in A["Q"]["programs"]():
        for early in range(4):
            for short in (True, False):
                key = str(early + (0 if short else 4))
                frame = books["trials"][tag][key]
                word = frame[str(J)]
                if (key, word) in seen:
                    continue
                for reverse in (False, True):
                    pre = A["prefix"](layout, cfg, turn, reverse, early)
                    shot = A["question"](pre, ids, short, reverse)
                    assert {
                        str(physical[i]): shot.words(i).tobytes().hex()
                        for i in np.flatnonzero(shot.debit + shot.credit)
                    } == frame
                    front = shot.front[0, : shot.credit[0]].tolist()
                    assert front == [0, 0, 2 if short else 0], (key, word, front)
                    assert seen.setdefault((key, word), [tag, key, word, front]) == [
                        tag,
                        key,
                        word,
                        front,
                    ]
    assert len(seen) == 64
    return sorted(seen.values())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new file.")
    path = HERE / "reports.json"
    results = {}
    for width, sense in A["A"]["MOUNTS"][1:]:
        results[str(width)] = trial(width, sense)
        print(width, len(results[str(width)]))
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(json.dumps(results, sort_keys=True) + "\n")
    assert json.loads(path.read_text()) == results
