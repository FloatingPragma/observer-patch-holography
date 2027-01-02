"""Reacquire the signed payment counts and one-unit releases in RADIAL.md."""

import sys
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from gzip import compress, decompress

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
G = run_path(str(HERE / "contact_chart.py"))
C = G["CENTER"]


def acquire(pair=False):
    import numpy as np

    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    data = None
    for flipped, back in ((False, False), (True, True)):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=flipped)
        links = {int(u): list(map(int, a.near[u])) for u in np.where(a.active)[0]}
        _, _, donors, launch = G["disk"](links)
        stations = [C]
        seen = {C}
        for u in stations:
            for v in links[u]:
                if v != a.sink and v not in seen:
                    stations.append(v)
                    seen.add(v)
        stations.sort()
        clean = Settlement(a)
        clean.advance(reverse=back)
        assert clean.settled and not len(clean.tape)

        def test(parent, u):
            b = reserve(parent, {u: 1})
            advance_reserved(b, {u: 1}, limit=2, reverse=back)
            pos = len(parent.words(u))
            assert len(b.words(u)) >= pos + 1
            send = int(b.words(u)[pos] & 7)
            v = links[u][send]
            at = len(parent.words(v))
            slot = int(b.words(v)[at] & 7) - 3
            assert 0 <= slot < 3 and a.priority[v, slot] == u
            return [u, pos, v, at]

        rows = []
        if pair:
            launch = [1122, 1037, 1136, 1348, 1465]
            x, y = {732: 8192}, {2124: 8192}
            choices = [(x,), (y,), ({**x, **y},), (x, y), (y, x)]
        else:
            choices = [({s: q},) for q in G["DOSES"] for s in [C, *donors]]
        for items in choices:
            b = clean
            for batch in items:
                b = reserve(b, batch)
                advance_reserved(b, batch, reverse=back)
                assert b.settled and not b.remaining
            source, dose = next(iter(items[0].items()))
            signed = []
            for u in stations:
                w = b.words(u) & 7
                counts = np.bincount(w, minlength=6)
                assert len(counts) == 6
                deb = int(counts[:3].sum())
                assert deb == int(b.debit[u]) and len(w) - deb == int(b.credit[u])
                out = w[w < 3]
                assert np.array_equal(out, (int(a.hand[u]) + np.arange(deb)) % 3)
                intake = {
                    int(v): int(n)
                    for v, n in zip(a.priority[u], counts[3:], strict=True)
                    if v >= 0
                }
                signed.append(
                    [*map(int, counts[:3]), *(intake.get(v, 0) for v in links[u])]
                )

            drops = [test(b, u) for u in launch] if pair or source == C else []
            if pair:
                if len(items) == 1:
                    rows.append([sorted(items[0]), signed, drops])
                else:
                    assert [signed, drops] == rows[2][1:]
            else:
                rows.append([dose, source, signed, drops])
            print(flipped, back, items, int(b.debit.sum()), flush=True)
        candidate = [
            a.sink,
            [[u, *links[u], int(a.hand[u])] for u in stations],
            [test(clean, u) for u in launch],
            rows,
        ]
        if data is None:
            data = candidate
        else:
            assert data == candidate
    return data


if __name__ == "__main__":
    pair = "--pair" in sys.argv[1:]
    flags = [arg for arg in sys.argv[1:] if arg != "--pair"]
    if not __debug__ or flags not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = json.dumps(acquire(pair), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / ("two_wells.json.gz" if pair else "radial.json.gz")
    if flags:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
