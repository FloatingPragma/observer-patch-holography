"""Reconstruct all direct records and the additional clock delivery from paid contacts."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "device.py"))
T = run_path(str(HERE.parents[1] / "read.py"))
DIGEST = "24c1372deca368b19b13dd18a77503475c81504008ebe336a7a669ebe846c03c"


def clock(chart, c, r, row):
    """Return the bits read at the same receiver's first two local receipts."""
    y, g, v, e = (c[t] for t in ("y", "g", "v", "e1"))
    words = row["words"]
    assert str(r) not in words and r in chart[y][0]
    # Determine the hands and masks from the preceding direct payment records.
    hand = {y: chart[y][0].index(r)}
    for u in (g, v):
        issues = [b % 8 for b in bytes.fromhex(words[str(u)]) if b % 8 < 3]
        hand[u] = (issues[-1] + 1) % 3
    (direct,) = bytes.fromhex(words[str(y)])
    assert direct // 8 in (5, 7)
    mask = defaultdict(int, {y: direct // 8, g: 7, v: 7})
    # e's only issue was to the second relay. Its credit reaches the gate on
    # that relay's last payment, after G's first issue to V.
    writer = bytes.fromhex(words[str(e)])
    assert len(writer) == 2 and sum(w % 8 >= 3 for w in writer) == 1
    stamps = defaultdict(int, {g: int(writer[0] % 8 >= 3)})
    additions = defaultdict(bytearray)
    front = []
    for u, n in ((y, 1), (g, 3), (v, 2), (y, 3)):
        for _ in range(n):
            k = hand[u]
            dst = chart[u][0][k]
            hand[u] = (k + 1) % 3
            assert dst >= 0 and dst != e
            additions[u].append(8 * mask[u] + k)
            additions[dst].append(8 * mask[u] + 3 + chart[dst][1].index(u))
            mask[dst] |= mask[u]
            stamps[dst] = max(stamps[u], stamps[dst])
            if dst == r:
                front.append(stamps[dst])
    data = {str(k): v.hex() for k, v in additions.items()}
    assert row["report"] == dict(front=front, added=data)
    first, second = additions[r]
    assert first // 8 in (5, 7) and second // 8 == 7 and front[0] == 0
    return int(first // 8 == 7), front[1]


def read(lab):
    chart = {int(u): v for u, v in lab["chart"].items()}
    cells = lab["cells"]
    assert len({u for c in cells for u in c.values()}) == 60
    response, reports = {}, {}
    for row, (cfg, gates, sides) in zip(lab["rows"], D["coverage"](), strict=True):
        all_words = {}
        for i, (c, local, gate, side) in enumerate(
            zip(cells, cfg, gates, sides, strict=True)
        ):
            _, expected = T["replay"](chart, c, local, gate, side)
            all_words.update(expected)
            for key, bit in zip(("eu", "e0", "e1"), local, strict=True):
                word = bytes.fromhex(row["words"][str(c[key])])
                assert len(word) == 2 + int(key == "eu" and side == 0)
                assert int(word[0] % 8 >= 3) == bit
            w = row["words"][str(c["xy"[side]])]
            (mark,) = bytes.fromhex(w)
            assert mark % 8 >= 3 and mark // 8 in (3 + 2 * side, 7)
            assert not row["words"][str(c["yx"[side]])]
            bit = int(mark // 8 == 7)
            assert response.setdefault((i, local, gate, side), bit) == bit
            assert bit == local[side * (1 + gate)]
        assert row["words"] == all_words
        assert ("report" in row) == bool(sides[0] and not gates[0])
        if "report" in row:
            pair = clock(chart, cells[0], lab["receiver"], row)
            assert reports.setdefault(cfg[0], pair) == pair == cfg[0][1:]
    assert len(response) == 128 and len(reports) == 8
    return response, reports


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    a, b, c = map(read, labs)
    assert a == b == c
    print(
        "192 native releases. All 128 local cases and eight writer comparisons on every placement."
    )
    return a


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    archive()
