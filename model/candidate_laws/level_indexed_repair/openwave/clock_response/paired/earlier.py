"""Keep all the earlier reports of H. Compare command order on matched openings."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def history(lab, q, seq):
    p, h = lab["sites"][:2]
    door = lab["chart"][str(h)][1].index(p)
    run = lab["runs"][f"{q}.{seq}"]
    word = bytes.fromhex(run["words"][str(h)])
    marks = iter(run["marks"][1])
    seen, entries = [], []
    cut = {}
    for op in word:
        value = next(marks) if op >= 3 else None
        entries.append((op, value))
        if op != 3 + door:
            continue
        seen.append(value)
        if len(seen) in (61, 66, 85, 90, 109, 114, 133, 136):
            cut[len(seen)] = tuple(entries)
        if len(seen) == 136:
            break
    assert len(seen) == 136
    bits = tuple(int(seen[t - 1] == seen[t - 2]) for t in (61, 85, 109, 133))
    return cut, seen, bits


def check():
    raw = decompress((HERE / "interval.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE / "test_interval.py"))["DIGEST"]
    for lab in json.loads(raw):
        histories = {
            seq: [history(lab, q, seq) for q in range(24)]
            for seq in ("AAA", "AAI", "AIA")
        }
        p, h = lab["sites"][:2]
        print("H", h)
        for seq, H in histories.items():
            print(seq, [len({c[t] for c, _, _ in H}) for t in (61, 85, 109, 133)])
            for i in range(3):
                pairs = Counter(bits[i : i + 2] for c, seen, bits in H)
                print(i, tuple(pairs[u // 2, u % 2] for u in range(4)))
        first, last = histories["AAI"], histories["AIA"]
        for a, b in zip(first, last, strict=True):
            assert a[0][90] == b[0][90] and a[2][:2] == b[2][:2]
        assert len({x[0][133] for x in last}) == 24
        assert all(
            a[0][109] != b[0][109] and a[0][133] != b[0][133]
            for a, b in zip(first, last, strict=True)
        )
        assert all(a[1][108] != b[1][108] for a, b in zip(first, last, strict=True))
        assert sum(
            a[1][132] != b[1][132] for a, b in zip(first, last, strict=True)
        ) == (10 if p == 662994 else 8)
        assert Counter(x[2][1:3] for x in first) == Counter(x[2][2:4] for x in last)
        print(
            "Different books",
            [
                sum(a[0][t] != b[0][t] for a, b in zip(first, last, strict=True))
                for t in (90, 109, 133, 136)
            ],
        )
        print(
            "Different latest Y",
            [
                sum(
                    a[1][t - 1] != b[1][t - 1] for a, b in zip(first, last, strict=True)
                )
                for t in (90, 109, 133, 136)
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
