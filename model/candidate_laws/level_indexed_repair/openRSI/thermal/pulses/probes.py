"""Check a native reading from either payer book alone."""

from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "single.py"))
D = M["D"]
TRAIN = M["TRAIN"]


def programs(c):
    prefix = (3,) * (53 - c) + (10,) * (8 + c)
    for j in range(15):
        yield (prefix + (10,) * j, TRAIN), False
    for j in (0, 14):
        yield (prefix + (10,) * j, (3,) * 11), True
    yield (prefix, TRAIN, (10,) * 14, TRAIN), False


def check():
    raw = decompress((HERE / "probes.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ae692d180d5d93e544c006d1daa32f9d0dbe2b88869230bdcce9f79ee77690fd"
    )
    data = loads(raw)
    assert [k for k, *_ in data] == [
        [r, 0, 0, c, 113, 118] for r in (False, True) for c in (0, 1)
    ]
    tables = {v: M["table"](v) for v in (21, 38)}
    for key, *rows in data:
        rev, c = key[0], key[3]
        books = set()
        responses = set()
        controls = []
        for (parts, watch), (stored, marks) in zip(programs(c), rows, strict=True):
            hand = dict(zip(D, M["S"]["START"][c], strict=True))
            tapes = []
            for program, tape in zip(parts, stored, strict=True):
                local = {u: bytearray() for u in D}
                start = hand.copy()
                for donor in program:
                    for u, w in M["S"]["pay"](hand, donor, rev).items():
                        local[u].extend(w)
                assert [w.hex() for w in local.values()] == tape
                tapes.append({v: bytes(w) for v, w in local.items()})
                if program == TRAIN:
                    assert hand == start
            if watch:
                n = len(tapes[0][21]) // 2
                answer = M["payers"](21, tapes[1][21], rev)
                assert n == 16 and len(marks) == n + len(answer)
                controls.append((tapes[0][21], marks[: n + 1], answer[:2]))
                continue
            assert not marks
            leading = len(parts) == 4
            if not leading:
                books.add(tapes[0][21])
                responses.add(M["payers"](21, tapes[1][21], rev)[:197])
            for v, (lookup, init) in tables.items():
                bits = [M["payers"](v, t[v], rev) for t in tapes]
                for u, w in zip(parts, bits, strict=True):
                    if u == TRAIN:
                        assert M["counts"](w) == M["PAIRS"][v]
                # Pass only the contiguous receipt bits between the two outer cuts.
                amount = M["decode"](
                    v,
                    lookup,
                    b"".join(bits[int(leading) :]),
                    None if leading else init[c],
                )
                exposure = parts[-2]
                assert amount == (exposure.count(3), exposure.count(10))
        assert len(books) == 1 and len(responses) == 15
        assert controls[0][:2] == controls[1][:2]
        assert controls[0][1][-2:] == [7, 7]
        assert [tuple(r[-1]) for r in controls] == [(0, 0), (0, 1)]
    print(
        "Four launches, each with 15 silent alternatives, two controls and one bracketed interval."
    )
    print(
        "Both meters recover both amounts on all 64 tests. All 72 sets of eight books replay."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
