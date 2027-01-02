"""Collect signed histories for PROFILES.md. Use --record only on first acquisition."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PULSE = 1360


def design(G, links):
    X, _, donors, _ = G["disk"](links)
    inv = {x: u for u, x in X.items()}
    stencil = {
        u: {inv[G["add"](X[u], X[t])]: X[t] for t in donors} for u in (1122, 1465)
    }
    watched = {381, 2013, 1122, 1465, *stencil[1122], *stencil[1465]}
    blocked = watched | {v for u in watched for v in links[u]} | {0, 5}
    centres = {
        u
        for u in X
        if G["norm"](X[u]) <= 64 and u % 2 == 0 and blocked.isdisjoint({u, *links[u]})
    }
    north = {u for u in centres if X[u][1] > 0}
    south = {u for u in centres if X[u][1] < 0}
    return (
        stencil,
        watched,
        centres,
        {
            "none": set(),
            "all": centres,
            "north": north,
            "south": south,
            "control": north,
        },
    )


def funding(links, centres, moved, control):
    grants = Counter({1739: 7})
    for u in sorted(centres):
        if u in moved:
            grants.update(links[u])
        else:
            grants[u] += 3
    if control:
        grants[1739] -= 1
        grants[1229] += 1
    assert sum(grants.values()) == 187
    return dict(grants)


def digest(data):
    return sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def acquire():
    import numpy as np

    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    cut = run_path(str(HERE / "acquire_guard.py"))["cut"]
    R = run_path(str(HERE / "radial.py"))
    sink, links, hand, _, _ = R["read"]()
    _, _, centres, cases = design(R["G"], links)
    sites = np.array(list(links))
    results = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and a.bea == 5
        assert np.array_equal(a.near[sites], list(links.values()))
        assert np.array_equal(a.hand[sites], list(hand.values()))
        assert a.sources == [5260, 5240, 16, 4326, 1786]
        assert all(a.mask[u] == 1 << i for i, u in enumerate(a.sources))
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape) and clean.progress[0] % 2 == 0
            rows = {}
            for key, moved in cases.items():
                grants = funding(links, centres, moved, key == "control")
                b = reserve(clean, grants)
                advance_reserved(b, grants, reverse=back)
                first = cut(b, links)
                rows[key] = [first if key in ("none", "control") else digest(first)]
                if key in ("north", "south", "control"):
                    pulse = {PULSE: 1}
                    c = reserve(b, pulse)
                    advance_reserved(c, pulse, reverse=back)
                    rows[key].append(digest(cut(c, links)))
                    print(
                        key,
                        b.credit[381],
                        b.credit[2013],
                        int(c.debit.sum()) - int(b.debit.sum()),
                        flush=True,
                    )
            if back:
                assert results[-1] == [rev, rows]
            else:
                results.append([rev, rows])
    return [a.sources, results]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "profiles.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
