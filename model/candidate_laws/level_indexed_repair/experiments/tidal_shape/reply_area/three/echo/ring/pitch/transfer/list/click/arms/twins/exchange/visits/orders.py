"""An arrival ordering from the other two arrival orderings on the same ring."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cancel.py"))
IDS = C["IDS"]
ROOT = C["V"].parent
PAIRS = (((21, 1), (3, 0), (23, 1)), ((38, 0), (8, 1), (10, 2)))


def compare(b, paid):
    labels = {(u, s): (v, r) for v, row in enumerate(paid) for r, u, s in row}
    positions = C["local_positions"](b)
    for cycle in PAIRS:
        pairs = []
        for sender, door in cycle:
            u = IDS.index(sender)
            pairs.append(
                [
                    (labels[u, j - 1], labels[u, j])
                    for j, step in enumerate(positions[u])
                    if step > 0 and b[u][j - 1] == door
                ]
            )
        for choice in product(*pairs):
            gaps = []
            for i in range(3):
                v, a = choice[i][1]
                w, m = choice[(i + 1) % 3][0]
                assert v == w and a != m
                gaps.append((IDS[v], m + 1, a + 1))
            yield gaps


def check():
    raw = decompress((ROOT / "split.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "e646a4bebfa3e964fce62e5e798d0b8a9eb4290a55950d26e30571e79b7457e0"
    )
    counts = Counter()
    offsets = Counter()
    for ix, (pr, pair, h, first, src, doses, cuts, words, marks) in enumerate(
        json.loads(raw), 1
    ):
        b = tuple(map(bytes.fromhex, words))
        paid = C["S"]["D"]["routes"](pr, b)
        for gaps in compare(b, paid):
            signs = [z > a for _, a, z in gaps]
            assert any(signs)
            counts[sum(signs)] += 1
            if ix == 58 and gaps == [(8, 191, 195), (10, 97, 95), (38, 98, 97)]:
                assert [
                    sum(z >= 3 for z in b[IDS.index(u)][min(i, j) : max(i, j)])
                    for u, i, j in gaps
                ] == [1, 1, 1]
                offsets["short"] += 1
            for i in range(3):
                if not signs[(i + 1) % 3]:
                    offsets[signs[i]] += 1
                    if not signs[(i + 2) % 3]:
                        assert signs[i]
    print(counts, offsets)
    assert counts[1] == 2594 and offsets["short"] == 1
    assert offsets[False] and offsets[True]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
