"""Verify long serial equivalence and the native readings under overlap."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
S = run_path(str(HERE / "serial.py"))
G = S["chart"](BASE / "late.json.gz")


def load(file, digest):
    raw = decompress((HERE / file).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def serial(hands):
    # One incoming from 31, cleared before the next. Exit, or pay 31 once.
    h = list(hands)
    v = 18
    while 18 <= v <= 20:
        k = h[v - 18]
        h[v - 18] = (k + 1) % 3
        v = G[v][k]
    assert v in (16, 22)
    return tuple(h), int(v == 16)


def forever(x, y):
    visited = set()
    word = []
    while (x, y) not in visited:
        visited.add((x, y))
        x, a = serial(x)
        y, b = serial(y)
        assert a == b
        word.append(a)
    return tuple(word)


def check():
    source = run_path(str(BASE / "check.py"))
    source["check"]()
    rows = json.loads(decompress((BASE / "late.json.gz").read_bytes()))
    data = load(
        "records.json.gz",
        "57681a297d47967938f032098f520be6f2712d56c0674b4f8c1ccaf2fbcc0f64",
    )
    for row in rows:
        k, r = row["key"], row["reverse"]
        assert row["ids"][16:21] == [31, 50, 46, 27, 71]
        initial = tuple(
            (d + sum(b < 3 for b in bytes.fromhex(w))) % 3
            for d, w in zip(row["first"], row["words"], strict=True)
        )
        states = []
        x, y = data[k + str(int(r))]
        n, entry, m, stamp = (
            (72, 164, 47, 17316) if k == "B" else (234, 536, 152, 17421)
        )
        for pair, block in zip([(19, 20), (20, 20)], [x, y], strict=True):

            def audit(h, w, adds):
                return source["AUDIT"]["ledger"](
                    row, h, list(map(bytes.fromhex, w)), adds, {}, {}
                )[0]

            assert all(
                not w for i, w in enumerate(block["lead"]) if i not in (18, 19, 20)
            )
            g = audit(initial, block["lead"], Counter(pair))
            states.append(g[18:21])
            for size, w in block["kept"].items():
                audit(g, w, {0: int(size)})
                assert w[0] == block["menu"][int(size) - 1]["word"]
        assert states == [(1, 1, 0), (1, 0, 1)]
        assert len(x["menu"]) == len(y["menu"]) == 404
        for j, (a, b) in enumerate(zip(x["menu"], y["menu"], strict=True), 1):
            u, v = [bytes.fromhex(t["word"]) for t in (a, b)]
            assert Counter(u) == Counter(v)
            assert (u != v) == (j == n)
            if j < n:
                assert a == b
            if j == n:
                assert u[entry - 1] >= 3 > v[entry - 1]
            if j > n:
                assert (a["marks"][m - 1], b["marks"][m - 1]) == (stamp, stamp - 1)
                # 0 receives this mark directly from 5 on an identifiable receipt.
                receipts = [q for q in u if q >= 3]
                assert 4 in receipts[max(0, m - 2) : m]
    print("Indefinite paired returns at 31", forever(*states))
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
