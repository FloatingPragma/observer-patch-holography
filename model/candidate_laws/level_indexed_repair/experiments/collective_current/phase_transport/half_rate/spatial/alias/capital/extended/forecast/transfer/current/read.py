"""Compare cumulative issued ordinals and received payments on the same 52 books."""

from collections import Counter
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

TRANSFER = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
LAB = TRANSFER["LAB"]
Q = TRANSFER["Q"]


def bit(page):
    n = len(page) - len(page.rstrip(b"\x03\x04\x05"))
    assert n in (1, 2)
    return n - 1


def predict(chart, circuits, j, w, words):
    a, d, r, _, _, _, e, _ = circuits[j]
    u, c, x, _, _, h, b, _ = circuits[j + 1]
    (v,) = set(chart[w][0]) - {a, b}
    y, near = bit(words[b]), bit(words[e])
    first, second = (h, r) if y else (c, u)
    residual = [(r, d), (d, e if near else r)] if y else [(u, c), (c, x)]
    path = [
        [(b, first)],
        [(b, first), (first, second)],
        [(b, w), (first, second), residual[0]],
        [(b, w), (w, v), *residual],
    ]
    return y, near, v, path


def compare(chart, free, funded, path):
    # Match the nth outgoing entry of each worker to the nth on its other copy.
    streams = [{v: bytearray() for v in chart} for _ in range(2)]
    for pair, expected in zip(zip(free, funded, strict=True), path, strict=True):
        extra = []
        for v, (out, inc) in chart.items():
            for slot, other in enumerate(out + inc):
                if other not in chart:
                    assert pair[0][v].count(slot) == pair[1][v].count(slot)
            for pages, stream in zip(pair, streams, strict=True):
                stream[v].extend(i for i in pages[v] if i < 3)
            left, right = (s[v] for s in streams)
            assert right.startswith(left)
            extra.extend((v, out[i]) for i in right[len(left) :])
        assert Counter(extra) == Counter(expected)
    assert all(all(s.values()) for s in streams)


def audit():
    TRANSFER["audit"]()  # digests, cut identities, bilateral contacts and U's clock
    rows = iter(json.loads(decompress(LAB["FILE"].read_bytes())))
    raw = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    results = Counter()
    records, flags = {}, {}
    for n, scan, key, _, marks in LAB["openings"]():
        _, readers, circuits, chart, _ = layouts[n]
        assert len(chart) == 52
        arms = LAB["A"]["LAB"]["appointments"](readers, circuits)
        books, _ = Q["validate_release"](chart, circuits, key, raw[f"{n}/{scan}"][key])
        for k in (1, len(marks)):
            words = TRANSFER["CHECK"](chart, books, marks[k - 1][0], readers[1], k)
            forecasts = [
                predict(chart, circuits, j, w, words)
                for j, (_, _, w) in enumerate(arms)
            ]
            *labels, branches = next(rows)
            assert labels == [n, scan, key, k]
            copies = [
                [TRANSFER["frame"](chart, page) for page in steps]
                for _, _, steps in branches
            ]
            for j, (y, near, v, path) in enumerate(forecasts):
                _, b, w = arms[j]
                u, c, _, s = readers[j + 1]
                assert branches[j + 1][0] == b
                free, funded, opposite = copies[0], copies[j + 1], copies[2 - j]
                compare(chart, free, funded, path)
                results[y, near] += 1
                for steps, grant in ((free, 0), (opposite, 0), (funded, 1)):
                    group = n, scan, j, k, grant
                    page = words[v] + b"".join(p[v] for p in steps)
                    assert records.setdefault(group, page) == page
                    flags.setdefault(group, set()).add(y)
                    assert [p[v] for p in steps[:3]] == [p[v] for p in free[:3]]
                    assert [len(p[v]) for p in steps] == [1, 2, 2, 1 + grant]
                    assert [min(p[v]) >= 3 for p in steps] == [False, True, False, True]
                    incoming = TRANSFER["contacts"]
                    assert sorted(incoming(chart, steps[3], v, True)) == sorted(
                        [s] + [w] * grant
                    )
                    assert (c in incoming(chart, steps[1], u, True)) == bool(y or grant)
    assert next(rows, None) is None
    assert len(records) == 32 and all(bits == {0, 1} for bits in flags.values())
    assert results == Counter({(0, 0): 96, (0, 1): 32, (1, 0): 96, (1, 1): 32})
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for (y, near), number in sorted(audit().items()):
        print(f"y={y} near={near}  {number} matched comparisons")
