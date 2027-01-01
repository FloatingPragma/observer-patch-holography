"""Read the cleared opening using only payments at 0 and clock parity from 5."""

from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "late.json.gz"
S = run_path(str(HERE / "serial.py"))
GRAPH = S["chart"](PARENT)
IDS = json.loads(decompress(PARENT.read_bytes()))[0]["ids"]
LENGTHS = (1924, 375, 2)


def branch(start, length):
    # A row is a possible opening. On a tree the only forbidden internal
    # cycles are two last issues pointing at each other.
    width = 1 if start == 21 else 10
    edges = [
        (i, k, v - start)
        for i, links in enumerate(GRAPH[start : start + width])
        for k, v in enumerate(links)
        if start <= v < start + width
    ]
    assert len(edges) == 2 * (width - 1)
    hands = ((np.arange(3**width)[:, None] // 3 ** np.arange(width)) % 3).astype("i1")
    for i, k, j in edges:
        if i < j:
            hands = hands[
                (hands[:, i] != (k + 1) % 3)
                | (hands[:, j] != (GRAPH[start + j].index(start + i) + 1) % 3)
            ]
    h = hands.T.copy()
    due = np.zeros_like(h)
    back = GRAPH[start].index(0)
    parity = np.zeros(len(hands), dtype="i1")
    first = np.full_like(parity, -1)
    reports = np.zeros((len(hands), length), dtype="i1")
    for j in range(length):
        # While 0 pays triples, one enters this arm with the even issues.
        # At the opposite service each worker spends its entire intake.
        for even in (True, False):
            incoming = np.zeros_like(h)
            if even:
                incoming[0] = 1
            else:
                ret = (back - h[0]) % 3 < due[0]
                reports[ret, j] = 1
                if start == 11:
                    parity ^= due[0] & 1
                    new = ret & (first < 0)
                    first[new] = parity[new]
                    reports[ret, j] += parity[ret] ^ first[ret]
            for i, k, q in edges:
                incoming[q] += (k - h[i]) % 3 < due[i]
            h = (h + due) % 3
            due = incoming
    return hands, reports


def classes(reports):
    # Binary and ternary answer keys. No hash or floating tolerance.
    keys = np.packbits(np.concatenate([reports > 0, reports == 2], axis=1), axis=1)
    return len(np.unique(keys.view("V" + str(keys.shape[1]))))


def tables():
    all_counts = []
    restricted = []
    out = []
    for base, depth in zip(GRAPH[0], LENGTHS, strict=True):
        hands, sigs = branch(base, depth)
        total = len(hands)
        back = GRAPH[base].index(0)
        free = int((hands[:, 0] != (back + 1) % 3).sum())
        assert classes(sigs) == total and classes(sigs[:, :-1]) < total
        print(IDS[base], depth, total, free, flush=True)
        all_counts.append(total)
        restricted.append(free)
        out.append((hands, sigs))
    assert all_counts == [17271, 16335, 3] and restricted == [9522, 9903, 2]
    assert (
        sum(
            n * int(np.prod(all_counts)) // m
            for n, m in zip(restricted, all_counts, strict=True)
        )
        == 1543973319
    )
    return out


def read(prefix, index):
    word = bytes.fromhex(prefix["word"])
    priority = prefix["priority"]
    assert sorted(priority) == [3, 5, 7]
    mark = iter(prefix["marks"])
    obs = {u: [] for u in priority}
    n = 0
    first = None
    for j in range(LENGTHS[0]):
        assert tuple(word[n : n + 3]) == tuple((word[0] + i) % 3 for i in range(3))
        n += 3
        for slot, u in enumerate(priority):
            value = 0
            if word[n] == 3 + slot:
                val = next(mark)
                value = 1
                if u == 5 and j < 375:
                    if first is None:
                        first = val
                    value += (val - first) % 2
                n += 1
            obs[u].append(value)
        assert word[n] == word[0]
    assert n + 1 == len(word) and next(mark, None) is None
    answer = [word[0]]
    for v, (hands, sigs) in zip(GRAPH[0], index, strict=True):
        pattern = obs[IDS[v]][: sigs.shape[1]]
        (k,) = np.flatnonzero((sigs == pattern).all(axis=1))
        answer.extend(hands[k].tolist())
    back = GRAPH[0][answer[0] - 1]
    assert GRAPH[back][answer[back] - 1] != 0
    return tuple(answer)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tables()
