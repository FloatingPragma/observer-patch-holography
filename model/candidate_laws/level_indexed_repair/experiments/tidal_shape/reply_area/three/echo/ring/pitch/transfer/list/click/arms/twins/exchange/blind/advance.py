"""Move only the four-unit grant. Compare signed issue histories after the switch."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "blind.py"))
OUT = HERE / "advance.json.gz"
SHA = "fcdacbfef2230c9c0f9696f44f751d0b4485e0a1404ec77330deb00b16c6caf4"


def native(record):
    rows = list(R["acquire"]("D"))
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as file:
            file.write(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data


def decide(book):
    # At a gap j compare the next entry with the present entry.
    gaps = [b[0] - a[0] for a, b in zip(book, book[1:])]
    j = next(
        t for t in range(5, len(gaps)) if gaps[t] == 2 or gaps[t - 1 : t + 1] == [1, 1]
    )
    start = j + 1 if gaps[j] == 2 else j - 1
    triple = book[start : start + 3]
    assert len(triple) == 3
    labels = tuple(v for _, v in triple)
    jumps = tuple(v - u for u, v in zip(labels, labels[1:]))
    # No registration of the other sponsor's first turn or of either grant.
    return start, jumps, 0 in jumps


def check():
    repeat = run_path(str(HERE / "repeat.py"))
    repeat["check"](OUT, SHA, "D")
    repeat["check"]()
    old = R["collect"]()
    new = R["collect"](OUT, SHA)
    assert set(old) == set(new)
    expected = {("A", 0): (2, 1), ("A", 1): (0, 2), ("D", 0): (2, 0), ("D", 1): (1, 1)}
    seen = Counter()
    for (key, m), panel in old.items():
        n = R["inspect"](panel, m)
        earlier = new[key, m]
        assert set(earlier) == {(0, "D"), (1, "D")}
        windows = []
        groups = {False: [], True: []}
        for i in range(2):
            a, x, _ = panel[i, "A"]
            b, y, _ = earlier[i, "D"]
            assert x[: n - 1] == y[: n - 1] and x[n + 1 :] == y[n + 1 :]
            assert [u[0] for u in x] == [u[0] for u in y]
            assert [u[1] for u in x[n - 1 : n + 1]] == [0, 1]
            assert [u[1] for u in y[n - 1 : n + 1]] == [1, 0]

            def prefix(h):
                return tuple(t for t in h[0] if t[0] < n)

            assert prefix(a[1]) == prefix(b[1])
            assert prefix(a[0]) != prefix(b[0])
            for rule, book, blocks in (("A", a, x), ("D", b, y)):
                window = blocks[n - 1 : n + 1]
                sizes = tuple(len(q[2]) for q in window)
                assert sorted(sizes) in ([2, 2], [1, 3])
                assert (3 in sizes) == bool(i ^ (rule == "D"))
                assert sum(q[0] for q in window) == sum(q[1] for q in window) == 1
                far = book[1][0]
                begin, jumps, aligned = decide(far)
                assert jumps == expected[rule, i] and aligned == (3 in sizes)
                assert begin == sum(t < n for t, v in far)
                groups[aligned].append(
                    tuple(tuple(u[t] for u in blocks) for t in (0, 1))
                )
                if m == 23:
                    # Extra four-turn blocks add two receipts. The internal and
                    # boundary gaps of the inserted block are 1 and 3.
                    q = repeat["Q"]["quiet"](key, key[1][i])[2][
                        R["D"]["outside"](key[1])[-1]
                    ]
                    assert 13 <= q <= 14 and begin >= q + 1
                    assert far[q - 1] == tuple(
                        u + v for u, v in zip(far[q - 3], (4, 2))
                    )
                    assert sorted(
                        [far[q - 1][0] - far[q - 2][0], far[q - 2][0] - far[q - 3][0]]
                    ) == [1, 3]
                windows.append((blocks[: n - 1], prefix(book[1])))
                seen[rule, i] += 1
        assert all(w == windows[0] for w in windows)
        # Each complete side list has the same multiplicity in both phase classes.
        for side in (0, 1):
            first, second = [
                Counter(z[side] for z in group) for group in groups.values()
            ]
            assert first == second and len(first) == 2
        assert len({w for group in groups.values() for w in group}) == 4
    assert seen == Counter({k: 40 for k in expected})
    print(
        "160 records. A local change reverses every triple. Three reports recover the phase.",
        seen,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv or "--record" in sys.argv:
        native("--record" in sys.argv)
    check()
