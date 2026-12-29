"""Price both directions at one clock's third and sixteenth actual motor receipts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
BENCH, SERVICE, S = (OLD[key] for key in ("BENCH", "SERVICE", "S"))


def acquire(level, width=4):
    static = BENCH["STATIC"]
    ref = json.loads(
        gzip.decompress(
            (static / ("small.json.gz" if level == 1 else "books.json.gz")).read_bytes()
        )
    )
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    previous = json.loads(
        gzip.decompress((HERE.parent / f"level{level}.json.gz").read_bytes())
    )
    old_sites = previous["names"]
    names = old_sites.copy()
    loc_to_name = {i: u for u, i in ids.items()}
    for k in (8, 9):
        for j in mesh.near[ids[names[k]]]:
            u = loc_to_name[int(j)]
            if u not in names:
                names.append(u)
    loc = [ids[u] for u in names]
    rows = {i: j for j, i in enumerate(loc)}
    ring, motor, clock = loc[:6], loc[12], loc[6]
    chart = [
        [
            [rows.get(int(j)) for j in mesh.near[i]],
            [rows.get(int(j)) for j in mesh.priority[i] if j >= 0],
        ]
        for i in loc
    ]
    offset = [chart[i][0].index((i - 1) % 6) for i in range(6)]
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in ref["sites"]]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[loc[:12]] = ref["initial"]
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    books, index, trials = [], {}, []

    def save(obj):
        key = json.dumps(obj, separators=(",", ":"))
        if key not in index:
            index[key] = len(books)
            books.append(obj)
        return index[key]

    def pages(b):
        result = [b.words(i).tobytes().hex() for i in loc]
        assert sum(map(len, result)) == 2 * int((b.credit + b.debit).sum())
        return result

    def price(b, dst):
        batch = S.reserve(b, [dst])
        before = pages(batch)
        status = SERVICE["mounted"](batch, [dst])
        if status == 8:
            assert before == pages(batch)
            S.advance_reserved(batch, {dst: 1}, limit=0)
            assert SERVICE["mounted"](batch, [dst]) == 0
        else:
            assert status == 0
        return [
            int(status == 8),
            [s[len(a) :] for a, s in zip(before, pages(batch), strict=True)],
        ]

    def run(cold, src, dst, control=None):
        b = S.reserve(cold, {src: 1, dst: 1, motor: 48})
        S.advance_reserved(b, {motor: 48}, limit=0)
        while not b.credit[clock]:
            assert SERVICE["mounted"](b, [motor]) == 0
        if control != "blank":
            S.advance_reserved(b, {dst if control == "funded" else src: 1}, limit=0)
        # Observer 0's catcher counts motor receipts regardless of science activity.
        # A motor turn pays it exactly once. Eligibility only selects the one science task.
        cuts = []
        for tick in range(2, 17):
            active = [i for i in ring if b.stock[i] > 1]
            assert len(active) <= 1
            if active:
                assert SERVICE["mounted"](b, active) == 0
            assert SERVICE["mounted"](b, [motor] * 3) == 0
            if tick in (3, 16):
                assert (
                    sum(
                        w % 8 == 3 + list(mesh.priority[clock]).index(motor)
                        for w in b.words(clock)
                    )
                    == tick
                )
                cuts.append(save([pages(b), price(b, dst)]))
        assert all(b.stock[i] == 1 for i in ring)
        return cuts

    trees = run_path(str(HERE.parent / "read.py"))["roots"]()
    controls = {}
    for j, tree in enumerate(trees):
        hands[ring] = [(a + b) % 3 for a, b in zip(tree, offset, strict=True)]
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        shots = []
        for i, k in ((2, 3), (3, 2)):
            shots.append(run(cold, ring[i], loc[6 + k]))
            if j == 0:
                for mode in ("blank", "funded"):
                    controls[f"{i}/{mode}"] = run(cold, ring[i], loc[6 + k], mode)
        trials.append(shots)
    return dict(names=names, chart=chart, books=books, trials=trials, controls=controls)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for lv in (1, 202):
        data = acquire(lv)
        if lv == 202:
            assert data == acquire(lv, 6)
        archive = HERE / f"level{lv}.json.gz"
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
        print(
            f"Level {lv} native clock gates and priced destinations verified",
            flush=True,
        )
