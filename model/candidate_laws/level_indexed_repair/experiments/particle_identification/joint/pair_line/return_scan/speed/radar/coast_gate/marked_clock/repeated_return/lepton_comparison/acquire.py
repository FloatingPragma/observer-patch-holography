"""A continuous 32,768-purchase exposure on the original work-mount optical catch."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
J, X, B = [A[k] for k in ("J", "X", "B")]
SITES = A["SITES"]
STOPS = (32, 207, 4096)


def take(width):
    opened, ids, optical = A["TRAP"]["mounted"](width, 1, "flight", X)
    optical = json.loads(json.dumps(optical))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "work/1"
    ]
    assert (
        optical == old["launch"]
        and optical["start"] == 1940
        and optical["last"][-1] == X
    )
    # Only six station books grow. Extend their tapes without changing the opening.
    with patch.dict(A["copy_bank"].__globals__, CYCLES=STOPS[-1]):
        exposure = A["Exposure"](opened, ids)
    b = exposure.b
    first = exposure.local()
    assert first == old["first"]
    names = {int(i): int(u) for u, i in ids.items()}
    charts = {
        str(u): [
            [names.get(int(v)) for v in arr[ids[u]]] for arr in (b.near, b.priority)
        ]
        for u in SITES
    }
    assert charts == old["charts"]
    sink = b.a.sink
    resident = int(b.stock[sink])
    initial = b.credit + b.debit
    sent = Counter()
    heard = Counter()
    for purchase in old["shots"][:8]:
        for u, v, *_ in purchase["tickets"]:
            sent[u] += 1
            heard[v] += 1
    counts = Counter()
    holding = Counter()
    checkpoint = {}
    for n in range(STOPS[-1]):
        for model in old["shots"][:8]:
            entry = exposure.grant(J)
            assert entry["parked"] == model["parked"]
            expected = [
                [u, v, s, h, issue + n * sent[u], receipt + n * heard[v]]
                for u, v, s, h, issue, receipt in model["tickets"]
            ]
            assert entry["tickets"] == expected
            route = [(t[0], t[1]) for t in entry["tickets"]]
            counts.update(route)
            assert len(entry["parked"]) == 1
            holding[entry["parked"][0][1]] += 1
            if (X, J) in route:
                assert route == [(J, X), (X, J), (J, B)] and entry["parked"][0][1] == B
        assert np.array_equal(b.stock[:sink], opened.stock[:sink]) and np.array_equal(
            b.stock[sink + 1 :], opened.stock[sink + 1 :]
        )
        assert np.array_equal(b.hand, opened.hand) and b.stock[sink] == resident + 8 * (
            n + 1
        )
        if n + 1 in STOPS:
            checkpoint[str(n + 1)] = {
                "cut": exposure.local(),
                "grants_at_J": 8 * (n + 1),
                "counts": {f"{u}/{v}": m for (u, v), m in counts.items()},
                "withdrawals": dict(holding),
            }
            print(f"collar {width}: {n + 1} cycles checked", flush=True)
    locations = sorted(ids[u] for u in SITES)
    assert np.flatnonzero(initial != (b.credit + b.debit)).tolist() == locations
    assert not b.page.any() and np.array_equal(b.known, opened.known)
    pages = {str(u): b.words(ids[u])[initial[ids[u]] :].tobytes().hex() for u in SITES}
    return dict(
        optical=optical,
        first=first,
        charts=charts,
        pages=pages,
        checkpoints=checkpoint,
        source=J,
        cycles=STOPS[-1],
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    book = HERE / "books.json.gz"
    if sys.argv[1:] and not book.exists():
        book.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(book.read_bytes()) == raw
