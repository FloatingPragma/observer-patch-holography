"""A single additional report from the two unused outlets."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path

from gzip import compress, decompress
from hashlib import sha256
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
C = run_path(str(HERE / "check.py"))
L = A["L"]
normal = L["grants"]


def extend(level):
    mesh, stages, out, end = L["build"](level)
    _, _, _, _, _, net, backs = L["base"](level)
    tree = L["connect"](mesh, out, net, backs)
    skip = (
        set(net)
        | set(out)
        | backs
        | {mesh.sink, 0, mesh.bea}
        | set(tree)
        | set(tree.values())
    )
    near = mesh.near.tolist()
    path = L["shortest"](near, out[3], {out[2]}, skip)
    assert path and not (set(path[1:-1]) & skip)
    dial, bank = mesh.hand.copy(), mesh.stock.copy()
    for u, v in zip(path, path[1:]):
        assert bank[u] == 0
        dial[u] = near[u].index(v)
    bank[path[1:-1]] = 1
    return (replace(mesh, hand=dial, stock=bank), stages, out, end), path


def extra(stages, word, out, q):
    yield from normal(stages, word, out, q)
    yield [out[3]], 1


def measure(level):
    lab, path = extend(level)
    mesh, stages, out, end = lab
    archive = C["load"]("cycle" + str(level), level)
    labels = ["".join(bits) for bits in product("01", repeat=4)]
    rows = {}
    sent = None
    for tag in labels:
        signs = list(map(int, tag))
        for w in labels:
            for q in (1, 2, 3):
                # The *same* apparatus with the new path present.
                # Keep the original grant list for either one-report question.
                L["grants"] = extra if q == 3 else normal
                b, stop = A["shoot"](lab, signs, w, q if q < 3 else 1, False)
                if q != 3:
                    sites, offsets = archive["columns"][str(q)]
                    assert np.flatnonzero(b.credit + b.debit).tolist() == sites
                    assert b.start[sites].tolist() == offsets
                    assert [stop, b.tape.tobytes().hex()] == archive["rows"][
                        tag + w + str(q)
                    ]
                    if q == 1:
                        before = b
                    continue
                rev, alt = A["shoot"](lab, signs, w, 1, True)
                assert stop == alt and np.array_equal(b.tape, rev.tape)
                assert np.array_equal(b.start, rev.start)
                assert np.array_equal(b.page, rev.page) and not b.known.any()
                assert not b.page[:, 1:].any()
                for h in (out[0], end):
                    assert np.array_equal(b.words(h), before.words(h))
                    assert np.array_equal(b.page[h], before.page[h])
                assert b.credit[out[2]] == 2
                if sent is None:
                    active = list(map(int, np.flatnonzero(b.credit + b.debit)))
                    idx = b.start[active].tolist()
                    sent = b.sent.copy()
                assert np.array_equal(b.sent, sent)
                assert idx == b.start[active].tolist()
                # Preserve the complete words and the final reader's original page.
                rows[tag + w + "3"] = [
                    stop,
                    b.tape.tobytes().hex(),
                    int(b.page[end, 0]),
                ]
        print(level, tag, len(rows), flush=True)
    return dict(
        level=level,
        sources=mesh.sources,
        stages=stages,
        outputs=out,
        last=end,
        path=path,
        cells={
            u: [
                mesh.address(u),
                mesh.near[u].tolist(),
                mesh.priority[u].tolist(),
                int(mesh.hand[u]),
                int(mesh.stock[u]),
            ]
            for u in active
        },
        columns={"3": [active, idx]},
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    for level in (202, 4, 5):
        data = measure(level)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"extra{level}.json.gz"
        if sys.argv[1:]:
            with target.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(target.read_bytes()) == raw
        print(level, sha256(raw).hexdigest(), flush=True)
