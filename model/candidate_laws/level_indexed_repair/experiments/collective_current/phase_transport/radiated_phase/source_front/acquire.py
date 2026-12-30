"""Trace a fresh choice and an authored pair along the unchanged paid pulse."""

from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))
RELEASE = run_path(str(HERE.parent / "loop_response/release.py"))
OFFSETS = ((1, -3), (4, -3), (7, -3), (10, -3))
SOURCE = (0, 0)
PAY = RIG["BASE"]["PAY"]


@lru_cache(maxsize=1)
def opening(stripe, outer):
    return RELEASE["opening"](stripe, outer)


def run(stripe, outer, reverse, delay, arm, bit=0, late=False, seal_only=False):
    foundation, coord = opening(stripe, outer)
    b = deepcopy(foundation)
    unmodified = int(np.count_nonzero(b.mask))
    b.mask.fill(0)
    assert not b.page.any()
    _, _, edges = RIG["RIG"]["layout"](202)

    def name(i):
        return 2 * int(b.a.names[i // 2]) + i % 2 if 0 <= i < b.a.sink else None

    src = coord[SOURCE]
    observe = tuple(coord[x] for x in OFFSETS)
    clocks = {i: coord[edges(x)[2]] for i, x in zip(observe, OFFSETS, strict=True)}
    src_clock = coord[edges(SOURCE)[1]]
    src_slot = 3 + list(b.priority[src]).index(src_clock)
    if delay:
        while src_slot not in b.words(src):
            b.advance(limit=1, reverse=reverse)
    start = int(b.credit[src] + b.debit[src])
    enter = int(b.debit[src])
    source_credit = int(b.credit[src])
    prep = []
    for side in RIG["ARMS"][arm]:
        path = RIG["PATHS"][side]
        # Write each arm's mark only at its own enrolment, on an actual payment.
        if bit or seal_only:
            assert b.mask[coord[path[0]]] == 0
            b.mask[coord[path[0]]] = 1 << side
        for x, y in zip(path, path[1:]):
            t = PAY(b, coord[x])
            assert list(map(int, t[:2])) == [name(coord[x]), name(coord[y])]
            prep.append(t)
    stamp = int(b.page[src, 0])
    if bit or seal_only:
        assert arm in ("both", "swapped")
        assert tuple(np.flatnonzero(b.page[:, 0])) == (src,)
        assert stamp == ((source_credit + 2) << 32) | (src + 1)
    stages = {}

    def install():
        assert not np.any(b.mask & bit)
        stages["choice"] = [int(b.debit[src]), int(b.credit[src])]
        stages["choice_layer"] = int(b.progress[0])
        b.mask[src] |= bit

    if bit and not late:
        install()
    paths = {"bit": {}, "seal": {}}
    layers = {}
    entries = {}

    def newly(k, i, payers, previous):
        cut = int(previous[i])
        for offset, w in enumerate(b.words(i)[cut:]):
            w = int(w)
            code = w % 8
            assert code >= 3
            u = int(b.priority[i, code - 3])
            if not payers[u]:
                continue
            j = int(previous[u])
            hits = [
                (j + a, int(s))
                for a, s in enumerate(b.words(u)[j:])
                if int(s) % 8 < 3 and int(b.near[u, int(s) % 8]) == i
            ]
            assert len(hits) == 1 and hits[0][1] // 8 == w // 8
            paths[k][i] = (u, hits[0][0], i, cut + offset)
            if k == "bit" and i in observe:
                layers[name(i)] = int(b.progress[0]) - stages["choice_layer"]
            return
        raise AssertionError((k, name(i), cut))

    for _ in range(52 - int(b.progress[0])):
        prev = b.debit + b.credit
        if bit or seal_only:
            has = b.mask & bit != 0
            sealed = b.page[:, 0] == stamp
        b.advance(limit=1, reverse=reverse)
        if bit or seal_only:
            for k, before, after in (
                ("bit", has, b.mask & bit != 0),
                ("seal", sealed, b.page[:, 0] == stamp),
            ):
                for v in np.flatnonzero(~before & after):
                    newly(k, int(v), before, prev)
            if late and "choice" not in stages and b.debit[src] > enter:
                install()
    if bit:
        assert "choice" in stages
    needed = {
        src,
        src_clock,
        *observe,
        *clocks.values(),
        *(coord[x] for p in RIG["PATHS"] for x in p),
    }
    witnesses = {}
    for k, mapping in paths.items():
        witnesses[k] = {}
        if not (bit or seal_only):
            continue
        for v in observe:
            steps = []
            u = v
            if u not in mapping:
                witnesses[k][name(v)] = None
                continue
            while u != src:
                h, a, vv, z = mapping[u]
                assert vv == u
                needed.update((h, vv))
                steps.append([name(h), a + 1, name(vv), z + 1])
                u = h
            witnesses[k][name(v)] = steps[::-1]
    for i in sorted(needed):
        entries[name(i)] = dict(
            book=b.words(i).tobytes().hex(),
            doors=[name(int(z)) for z in b.near[i]],
            inlets=[name(int(z)) for z in b.priority[i]],
        )
    endpoint_pages = {}
    for i in (src, *observe):
        val = int(b.page[i, 0])
        endpoint_pages[name(i)] = (
            [name((val & 0xFFFFFFFF) - 1), val >> 32] if val else None
        )
    return dict(
        source=[name(src), name(src_clock), start, source_credit],
        prep=prep,
        masks_removed=unmodified,
        endpoint_pages=endpoint_pages,
        bit_layers=layers,
        clocks={name(i): name(v) for i, v in clocks.items()},
        stages=stages,
        books=entries,
        witnesses=witnesses,
    )


def main():
    data = {}
    for stripe, outer, rev in ((44, 47, False), (44, 51, True), (68, 75, False)):
        for d in (0, 1):
            rows = {}
            for arm in ("blank", "left", "right", "both", "swapped"):
                rows[arm] = run(stripe, outer, rev, d, arm)
            for bit, late, arm in (
                (8, False, "both"),
                (16, False, "both"),
                (8, True, "both"),
                (16, True, "both"),
                (8, False, "swapped"),
            ):
                rows[f"{arm}/{bit}/{int(late)}"] = run(
                    stripe, outer, rev, d, arm, bit, late
                )
            rows["seal_only"] = run(stripe, outer, rev, d, "both", seal_only=True)
            data[f"{stripe}/{outer}/{int(rev)}/{d}"] = rows
            print(stripe, outer, int(rev), d, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
