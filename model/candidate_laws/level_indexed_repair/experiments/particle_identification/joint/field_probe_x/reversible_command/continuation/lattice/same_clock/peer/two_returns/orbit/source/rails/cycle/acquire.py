"""A single paid write, four successive choices and a late detector."""

import ctypes
from dataclasses import replace
from pathlib import Path
from itertools import product
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "layout.py"))
from engine import FIELDS, Settlement, View, native  # noqa: E402


def shoot(lab, signs, word, query, reverse):
    mesh, stages, out, end = lab
    mask = mesh.mask.copy()
    mask[mesh.sources] = [3 + 4 * i for i in signs]
    opening = replace(mesh, mask=mask)
    grants = list(L["grants"](stages, word, out, query))
    # Independent queue reserves space for the final totals only.
    stock = opening.stock.copy()
    for homes, n in grants:
        stock[homes] += n
    b = Settlement(replace(opening, stock=stock))
    b.stock[:] = opening.stock
    b.a = opening
    kernel = native()
    ref = ctypes.byref(View(*(getattr(b, f).ctypes.data for f in FIELDS)))
    counts = []
    for step, (homes, n) in enumerate([([], 0), *grants]):
        if homes:
            script = np.array([v for u in homes for v in (-1 - u, n)], dtype=np.int32)
            assert (
                kernel.mounted(
                    ref,
                    opening.sink,
                    opening.bea,
                    b.front.shape[1],
                    script.ctypes.data,
                    len(script),
                )
                == 0
            )
        b.progress[1] = 0
        assert (
            kernel.advance(
                ref, opening.sink, opening.bea, b.front.shape[1], reverse, -1
            )
            == 0
        )
        assert b.settled and b.stock.min() >= 0 and b.stock.max() == 1
        counts.append(int(b.credit.sum()))
        if step % 3 == 0:
            idx = step // 3
            readers = out if idx == 4 else stages[idx][0]
            assert all(b.credit[u] == 1 and b.debit[u] == 0 for u in readers), (
                idx,
                b.credit[readers],
                b.debit[readers],
            )
            if idx == 4:
                assert b.credit[end] == 0
    for x, y in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(x, y)
    assert np.array_equal(b.credit + b.debit, np.diff(b.start))
    assert b.credit.sum() == b.debit.sum() and b.stock.sum() == stock.sum()
    assert b.credit[end] == 1 and b.debit[end] == 0
    return b, counts


def acquire(level):
    lab = L["build"](level)
    a, stages, out, last = lab
    # Books in compact receiver order, with one chart per placement.
    rows = {}
    decoder = {}
    roster = set()
    controls = {}
    for raw in product("01", repeat=4):
        tag = "".join(raw)
        signs = tuple(map(int, raw))
        for turns in product("01", repeat=4):
            word = "".join(turns)
            for query in (1, 2):
                b, stop = shoot(lab, signs, word, query, False)
                rev, alt = shoot(lab, signs, word, query, True)
                assert stop == alt and np.array_equal(b.tape, rev.tape)
                assert np.array_equal(b.page, rev.page) and not b.known.any()
                assert np.array_equal(b.start, rev.start)
                incoming = tuple(map(int, b.words(out[0])[:2] // 8))
                reading = (b.words(last).tobytes(), tuple(map(int, b.page[last])))
                assert decoder.setdefault(reading, incoming) == incoming
                if query not in controls:
                    sites = list(map(int, np.flatnonzero(b.credit + b.debit)))
                    controls[query] = (sites, b.start[sites].tolist(), b.sent.copy())
                    roster.update(sites)
                sites, idx, sent = controls[query]
                assert np.array_equal(sent, b.sent)
                assert idx == b.start[sites].tolist()
                rows[tag + word + str(query)] = [stop, b.tape.tobytes().hex()]
        print(level, tag, len(rows), flush=True)
    assert len(decoder) == 4 and set(decoder.values()) == set(product((3, 7), repeat=2))
    return dict(
        level=level,
        sources=a.sources,
        stages=stages,
        outputs=out,
        last=last,
        cells={
            u: [
                a.address(u),
                a.near[u].tolist(),
                a.priority[u].tolist(),
                int(a.hand[u]),
                int(a.stock[u]),
            ]
            for u in sorted(roster)
        },
        columns={q: [sites, idx] for q, (sites, idx, _) in controls.items()},
        rows=rows,
    )


if __name__ == "__main__":
    from gzip import compress, decompress
    from hashlib import sha256
    import json

    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new archives.")
    for level in (202, 4, 5):
        report = acquire(level)
        raw = json.dumps(report, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"cycle{level}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(level, sha256(raw).hexdigest(), flush=True)
