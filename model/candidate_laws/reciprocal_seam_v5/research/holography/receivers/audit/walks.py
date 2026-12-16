"""Literal port walks, without global codes, hashes, class labels or named suppliers."""

import argparse
import json
from functools import cache
from itertools import product
from pathlib import Path
from struct import Struct

import numpy as np

HERE = Path(__file__).resolve().parent
ROW = Struct("<IHHBH")
INDEX = Struct("<i")
PEERS = Struct("<III")
TAPE = Struct("<bbbbbbbb")


def audit(joined, contacts, shell=False):
    early = json.loads((HERE.parent / "early.json").read_text())
    late = json.loads((HERE.parent / "identity.json").read_text())
    n = early["origins"]
    size = (contacts / "index.i32").stat().st_size // INDEX.size

    def read(f, form, k):
        f.seek(form.size * k)
        return form.unpack(f.read(form.size))

    with (
        joined.open("rb") as journal,
        (contacts / "index.i32").open("rb") as idx,
        (contacts / "neighbors.u32").open("rb") as edges,
        (contacts / "electric.i8").open("rb") as meter,
    ):

        def locate(key):
            # Used once to locate the offered pair, before removing both names.
            def find(knob, lo, hi):
                while lo < hi:
                    mid = (lo + hi) // 2
                    if knob(mid) < key:
                        lo = mid + 1
                    else:
                        hi = mid
                return lo

            k = find(lambda i: read(journal, ROW, i)[0], 0, n)
            assert read(journal, ROW, k)[0] == key

            # The sparse index is not ordered where a row is outside the overlap.
            def next_match(start, stop):
                idx.seek(INDEX.size * start)
                while start < stop:
                    block = np.frombuffer(
                        idx.read(min(stop - start, 1 << 16) * INDEX.size), dtype="<i4"
                    )
                    active = block >= 0
                    if active.any():
                        return start + int(active.argmax())
                    start += len(block)
                return stop

            lo, hi = 0, size
            while lo < hi:
                mid = (lo + hi) // 2
                end = next_match(mid, hi)
                if end < hi and read(idx, INDEX, end)[0] < k:
                    lo = end + 1
                else:
                    hi = mid
            lo = next_match(lo, size)
            assert read(idx, INDEX, lo)[0] == k
            return lo

        @cache
        def local(i):
            k = read(idx, INDEX, i)[0]
            assert 0 <= k < n
            _, a, b, l, p = read(journal, ROW, k)
            lag = [(l // 3**d) % 3 - 1 for d in range(5)]
            versions = (
                a,
                a - lag[0],
                a - lag[1],
                a - lag[2],
                b,
                b - lag[3],
                b - lag[4],
            )
            ingress = tuple((p >> (2 * (1 + d))) & 3 for d in range(7))
            currents = read(meter, TAPE, i)[:3]
            out = []
            back = []
            for s, j in enumerate(read(edges, PEERS, i)):
                if currents[s] == -128 or j >= size or read(idx, INDEX, j)[0] < 0:
                    out.append(None)
                    back.append(3)
                    continue
                peers = read(edges, PEERS, j)
                assert peers.count(i) == 1
                t = peers.index(i)
                assert read(meter, TAPE, j)[t] == -currents[s]
                out.append(j)
                back.append(t)
            return (versions, ingress, p & 3, currents, tuple(back)), tuple(out)

        def walk(i, path):
            for s in path:
                if i is None:
                    break
                i = local(i)[1][s]
            return local(i)[0] if i is not None else None

        def witness(pair, max_depth, skip=False):
            a, b = map(locate, pair)
            fields = ("versions", "ingress", "load", "currents", "reverse")
            checks = 0
            for depth in range(max_depth + 1):
                changed = []
                for path in product(range(3), repeat=depth):
                    left, right = walk(a, path), walk(b, path)
                    checks += 1
                    if left is None or right is None:
                        assert left == right
                        continue
                    diff = {
                        f: [x, y]
                        for f, x, y in zip(fields, left, right, strict=True)
                        if x != y and not (skip and f == "reverse")
                    }
                    if diff:
                        changed.append({"path": path, "diff": diff})
                if changed:
                    return {
                        "pair": pair,
                        "first": depth,
                        "compared": checks,
                        "changed": len(changed),
                        "example": changed[0],
                    }
            return {"pair": pair, "first": None, "compared": checks}

        if shell:
            # In this entire shell even the strongest radius-four witness survives.
            # No matching ambiguity with another shell is possible, as the C
            # first receipt appears in every root measurement.
            target = 12220
            roots = []
            pos = 0
            kind = np.dtype([("skip", "V4"), ("c", "<u2"), ("rest", "V5")])
            journal.seek(0)
            idx.seek(0)
            base = 0
            while buf := idx.read(1 << 21):
                owners = np.flatnonzero(np.frombuffer(buf, dtype="<i4") >= 0)
                measurements = np.frombuffer(journal.read(len(owners) * 11), kind)
                roots.extend((owners[measurements["c"] == target] + base).tolist())
                base += len(buf) // 4
                pos += len(owners)
            assert pos == n and base == size

            def shell_counts():
                unresolved = [roots]
                unique = 0
                trace = []
                for depth in range(6):
                    kept = []
                    for ids in unresolved:
                        groups = {}
                        paths = list(product(range(3), repeat=depth))
                        for root in ids:
                            signature = tuple(walk(root, path) for path in paths)
                            groups.setdefault(signature, []).append(root)
                        for group in groups.values():
                            if len(group) == 1:
                                unique += 1
                            else:
                                kept.append(group)
                    assert unique + sum(map(len, kept)) == len(roots)
                    trace.append(
                        [unique + len(kept), unique, max(map(len, kept), default=1)]
                    )
                    unresolved = kept
                assert trace[-1] == [len(roots), len(roots), 1] and trace[-2][-1] == 2
                return trace

            assert all(i in roots for i in map(locate, early["trace"][-2]["witness"]))
            return {"c": target, "origins": len(roots), "trace": shell_counts()}
        example = [row["key"] for row in early["initial"]]
        first = witness(example, 0)
        assert first["first"] == 0 and "currents" in first["example"]["diff"]
        traces = []
        for stage in early["trace"][:-1]:
            w = witness(stage["witness"], 5)
            assert w["first"] is not None and w["first"] > stage["round"]
            traces.append(w)
        last = traces[-1]
        assert last["first"] == 5 and last["compared"] == 364
        stubborn = late["trace"][-1]["witness"]
        equal = witness(stubborn, 6, True)
        assert equal["first"] is None
        distinct = witness(stubborn, 0)
        assert list(distinct["example"]["diff"]) == ["reverse"]
        return {
            "early": traces,
            "initial": first,
            "without_reverse": equal,
            "with_reverse": distinct,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("joined", type=Path)
    parser.add_argument("contacts", type=Path)
    parser.add_argument("--shell", action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit(args.joined, args.contacts, args.shell), indent=2))
