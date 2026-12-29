"""Find the exact physically shortest reach of all-ternary-dark stock."""

from collections import Counter, deque
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PROFILE = run_path(str(HERE.parent / "profile.py"))


def distances(start, adjacent, limit=None):
    seen = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if limit is not None and seen[u] >= limit:
            continue
        for v in adjacent(u):
            if v not in seen:
                seen[v] = seen[u] + 1
                queue.append(v)
    return seen


def survey():
    names, rows, _, forms = PROFILE["study"]()
    dark = {u for u, form in forms.items() if not form}
    assert len(dark) == 3412

    def peers(u):
        return [v for v in rows[u] if v in dark]

    def physical(u):
        return 2 * names[u // 2] + u % 2

    @cache
    def real(u):
        return tuple(PROFILE["LEVELS"]["door"](202, u, k)[0] for k in range(3))

    remaining = set(dark)
    sizes = []
    while remaining:
        comp = set(distances(min(remaining), peers))
        sizes.append(len(comp))
        remaining -= comp
    assert len(sizes) == 2342 and max(sizes) == 70
    counts = Counter()
    longest = []
    for u in sorted(dark):
        induced = distances(u, peers)
        actual = distances(physical(u), real, max(induced.values()))
        for v, n in induced.items():
            if v > u and actual[physical(v)] == n:
                counts[n] += 1
                if n >= 17:
                    longest.append((u, v))
    assert max(counts) == 17 and len(longest) == 8
    u, v = 62, 469
    assert (u, v) in longest
    ds = distances(v, peers)
    route = [u]
    while route[-1] != v:
        route.append(min(j for j in peers(route[-1]) if ds[j] + 1 == ds[route[-1]]))
    assert len(route) == 18
    return names, rows, route


def acquire(names, rows, route):
    from dataclasses import replace
    import numpy as np

    base = run_path(str(HERE.parents[3] / "propagation/ordinary_front/work/acquire.py"))
    op = base["prepare"](202)
    assert names == op.names
    results = {}
    for gated in (0, 1):
        terminal = route[8] if gated else route[-1]
        h = op.hand.copy()
        for u, v in zip(route, route[1:]):
            h[u] = rows[u].index(v)
        for grant in (0, 1):
            stock = op.active.astype(np.int32)
            stock[route[0]] += grant
            stock[route[-1]] = stock[terminal] = 0
            bank = base["Settlement"](
                replace(op, stock=stock, hand=h, mask=np.zeros_like(op.mask))
            ).advance()
            assert bank.settled and not bank.stock[-1]
            logs = {
                str(i): bank.words(i).tobytes().hex()
                for i in np.flatnonzero(bank.credit + bank.debit)
            }
            roster = {i: op.priority[i].tolist() for i in route}
            results[f"{gated}/{grant}"] = dict(logs=logs, roster=roster)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Use assertions; --native reacquires, --record creates missing books."
        )
    names, rows, route = survey()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        raw = json.dumps(
            acquire(names, rows, route), sort_keys=True, separators=(",", ":")
        ).encode()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    data = json.loads(gzip.decompress(path.read_bytes()))
    for gated in (0, 1):
        for grant in (0, 1):
            case = data[f"{gated}/{grant}"]
            expected = {}
            active = route[:9] if gated else route
            if grant:
                for u, v in zip(active, active[1:]):
                    expected.setdefault(str(u), bytearray()).append(rows[u].index(v))
                    expected.setdefault(str(v), bytearray()).append(
                        3 + case["roster"][str(v)].index(u)
                    )
            assert case["logs"] == {u: book.hex() for u, book in expected.items()}
    print(
        "3,412 zero-slope sites; 2,342 components; 8 endpoint pairs at maximum physical shortest distance 17. Four native exposures match."
    )
