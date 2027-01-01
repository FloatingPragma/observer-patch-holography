"""After Z offer one local advance at each V, then release everything."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[1] / "acquire.py"))
DRV = P["LAB"]["DRV"]
WHOLE = {
    5: 2,
    6: 1,
    21: 1,
    73: 2,
    77: 1,
    78: 1,
    1026: 2,
    1028: 9,
    1031: 2,
    1042: 1,
    1044: 1,
    1053: 2,
    1121: 1,
    1563: 1,
    2051: 2,
    2054: 1,
}
COLLAR = {
    32674306: 10,
    32674311: 1,
    32674329: 1,
    32674334: 2,
    32674421: 9,
    32674431: 2,
    32676890: 1,
    32676892: 2,
    32676895: 2,
    32676905: 1,
    32676907: 2,
    32676910: 1,
    32676985: 2,
    32676989: 1,
    33360901: 2,
    33360902: 1,
}


def report(trial, ids, grants, stations, policy, reverse):
    b = DRV["fork"](trial)
    engine = DRV["native"]()
    view = DRV["View"](*(getattr(b, f).ctypes.data for f in DRV["FIELDS"]))
    commands = []
    for h, n in grants.items():
        commands.extend((-1 - ids[h], n))
    if policy < 2:
        for u in stations[::-1] if reverse else stations:
            w = [int(x) // 8 for x in b.words(u) if x % 8 >= 3]
            assert len(w) == 2 and w[0] in (5, 7) and w[1] in (3, 7)
            if w[policy] == 7:
                commands.append(u)
    script = np.asarray(commands, dtype=np.int32)
    assert (
        engine.mounted(
            ctypes.byref(view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            script.ctypes.data,
            len(script),
        )
        == 0
    )
    b.progress[1] = 0
    assert b.progress[0] % 2 == 0
    assert (
        engine.advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert b.settled and b.stock.sum() == trial.stock.sum() + sum(grants.values())
    assert (
        b.stock[:-1].max() == 1
        and b.stock.min() >= 0
        and b.credit.sum() == b.debit.sum()
    )
    return b


def acquire(archive):
    width, sense = archive["mount"]
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    grants = WHOLE if width == 4 else COLLAR
    stations = [ids[c["v"]] for c in cells]
    quiet = P["A"]["Settlement"](a).advance()
    physical = {i: h for h, i in ids.items()}
    books = {}
    ref = None
    for tag, cfg, turn in P["Q"]["programs"]():
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        row = books[tag] = {}
        for reverse in (False, True):
            trial = P["release"](start, ids, cells, (0, 0, 0), -1 if reverse else 1)
            for h, word in archive["records"][tag + "0"].items():
                assert trial.words(ids[int(h)]).tobytes().hex() == word
            for i, name in enumerate(("first", "second", "none")):
                b = report(trial, ids, grants, stations, i, reverse)
                frame = {}
                for s in np.flatnonzero(b.credit + b.debit):
                    u = physical[s]
                    if str(u) not in chart:
                        chart[str(u)] = [
                            [P["A"]["physical"](a, int(d)) for d in side[s]]
                            for side in (a.near, a.priority)
                        ]
                    frame[u] = b.words(s).tobytes().hex()
                if ref is None:
                    ref = tuple(x.copy() for x in (b.hand, b.sent, b.credit, b.stock))
                assert all(
                    np.array_equal(x, y)
                    for x, y in zip(
                        ref, (b.hand, b.sent, b.credit, b.stock), strict=True
                    )
                )
                assert row.setdefault(name, frame) == frame
        if len(books) % 32 == 0:
            print(width, len(books), flush=True)
    return dict(mount=archive["mount"], grants=grants, chart=chart, books=books)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new archives.")
    labs = json.loads(decompress((HERE.parents[1] / "books.json.gz").read_bytes()))
    for lab in labs:
        width = lab["mount"][0]
        raw = json.dumps(acquire(lab), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"books{width}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest(), flush=True)
