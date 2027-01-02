"""Native purchases and signed records for SHIELD.md. Run with --record once."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
U = 1338


def cut(b, links):
    import numpy as np

    sites = np.array(list(links))
    assert b.settled and not b.remaining and np.all(b.stock[sites] == 1)
    assert int((b.credit + b.debit)[sites].sum()) == len(b.tape)
    return [
        int(b.progress[0]) % 2,
        [[u, b.words(u).tobytes().hex()] for u in links if b.credit[u] or b.debit[u]],
        [[u, int(b.mask[u])] for u in links if b.mask[u]],
        [
            [u, k, int(v)]
            for u in links
            if b.page[u].any()
            for k, v in enumerate(b.page[u])
            if v
        ],
        [[u, *map(int, b.known[u])] for u in links if b.known[u].any()],
        [b.front[i, : int(b.credit[u])].tolist() for i, u in enumerate((0, b.a.bea))],
        [getattr(b, name).tolist() for name in ("direct", "first", "offer", "ack")],
    ]


def acquire():
    import numpy as np

    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, _ = run_path(str(HERE / "radial.py"))["read"]()
    sites = np.array(list(links))

    results = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and a.bea == 5
        assert np.array_equal(a.near[sites], list(links.values()))
        assert np.array_equal(a.hand[sites], list(hand.values()))
        assert all(u in links for u in a.sources)
        assert all(a.mask[u] == 1 << i for i, u in enumerate(a.sources))
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape) and clean.progress[0] % 2 == 0
            cases = []
            for initial in ({U: 3}, dict.fromkeys(links[U], 1)):
                b = clean
                rows = []
                for batch in (initial, {U: 128}):
                    b = reserve(b, batch)
                    advance_reserved(b, batch, reverse=back)
                    rows.append(cut(b, links))
                cases.append(rows)
            if back:
                assert results[-1] == [rev, cases]
            else:
                results.append([rev, cases])
            print("Reversed priority", rev, "reversed traversal", back, flush=True)
    return [a.sources, results]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "shield.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
