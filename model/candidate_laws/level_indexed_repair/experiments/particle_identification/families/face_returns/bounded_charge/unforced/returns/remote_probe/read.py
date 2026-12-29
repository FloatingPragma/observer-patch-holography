"""Check the complete new receipts, both directions of each bond and the opened vacancy."""

from collections import Counter, defaultdict
from pathlib import Path
import json, gzip

HERE = Path(__file__).resolve().parent
SINK = 6452


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def score(book, sites, grants):
    outgoing = defaultdict(list)
    incoming = defaultdict(list)
    exits = Counter()
    change = Counter(grants)
    for name, (_, _, raw) in book["books"].items():
        u = int(name)
        _, near, priority = sites[name]
        for word in bytes.fromhex(raw):
            k = word % 8
            assert 0 <= k < 6
            if k < 3:
                v = near[k]
                change[u] -= 1
                change[v] += 1
                if v == SINK:
                    exits[u, k] += 1
                else:
                    outgoing[u, v].append(word >> 3)
            else:
                incoming[priority[k - 3], u].append(word >> 3)
    assert outgoing == incoming
    assert {int(k): x for k, x in book["stock"].items()} == {
        k: x for k, x in change.items() if x
    }
    edges = Counter({key: len(t) for key, t in outgoing.items()})
    return edges, exits


def main():
    data = load(HERE / "books.json.gz")
    sites = data["sites"]
    drives = data["drives"]
    cases = {}
    for key, book in data["runs"].items():
        cut, drive, keep, hole = key.split("/")
        cases[int(cut), drive, keep, hole] = score(book, sites, drives[drive])
    assert len(cases) == 22
    two_pairs = {(3048, 3227): 1, (3227, 3048): 1, (3048, 2877): 1, (2877, 3048): 1}
    for (cut, drive, keep, hole), (old, out0) in cases.items():
        if cut != 247:
            continue
        new, out1 = cases[251, drive, keep, hole]
        if hole == "3227" and drive == "local":
            assert old == {(3048, 3227): 1} and not out0
            assert sum(out1.values()) == 1 and next(iter(out1))[0] == 6259
            assert sum(new.values()) + sum(out1.values()) == 990
            continue
        diff = old.copy()
        diff.subtract(new)
        expected = {} if keep == "0" and drive in ("blank", "remote") else two_pairs
        assert {e: n for e, n in diff.items() if n} == expected and out0 == out1
        assert sum(out0.values()) == len(drives[drive]) + int(keep)
    print(
        "22 complete exposures; closed cases agree at every collecting door and in signed crossings on every bond."
    )
    print(
        "Local grant with the 3227 vacancy: one captured transfer versus 990 payments ending at 6259's collecting door."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
