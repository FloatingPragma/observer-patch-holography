"""What reaches the high reference at its only receipt? No source order input."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / "read.py"))
load = BASE["load"]


def decision(mark, junction):
    if junction == 2:
        return "unresolved"
    assert junction == 1
    return "high" if mark else "low"


def receipt(group, record, key, peer, tag):
    """Match both ends and reconstruct the delivered stamp without reading front."""
    original = group["runs"][key]
    row = record["runs"][key]
    assert len(row["before"]) == len(original["before"])
    old = [group["prefix"], *original["before"], *original["after"]]
    new = [record["prefix"], *row["before"], *row["after"]]
    sites = group["sites"]
    stamp, bit = Counter(), Counter()
    if tag is not None:
        bit[tag] = 1
    received = []
    for frame, expected in zip(new, old, strict=True):
        # No station issues and receives in one half-service.
        raw = {u: bytes.fromhex(w) for u, w in frame.items()}
        plain = {u: bytes(b % 8 for b in w).hex() for u, w in raw.items()}
        assert plain == expected
        events = BASE["histories"](group, plain)
        for i, words in events.items():
            assert len({issue for issue, _ in words}) == 1
            for b, (issue, v) in zip(raw[str(sites[i])], words, strict=True):
                assert b // 8 == bit[i if issue else v]
                if issue:
                    continue
                stamp[i] = stamp[i] + 1 if i == peer else max(stamp[i], stamp[v])
                bit[i] |= bit[v]
                if i == 8:
                    assert v == 2
                    received.append((b // 8, stamp[i]))
    (mark, report), = received
    assert row["final"] == [report]
    return mark, report


def verify():
    BASE["verify"]()
    data = load(HERE / "stamps.json.gz")
    original = load(HERE / "books.json.gz")
    expected = {"early": "low", "late": "high", "meeting": "unresolved", "off": "high"}
    assert data.keys() == original.keys()
    total = Counter()
    for level in data:
        for record, group in zip(data[level], original[level], strict=True):
            sites = group["sites"]
            peers = [i for i in range(12) if sites[i] % 2 != sites[8] % 2]
            assert peers == [0, 2, 4, 7, 9, 11]
            settings = [(p, None) for p in peers] + [(2, i) for i in range(6)]
            assert set(record) == {f"{p}/{t}" for p, t in settings}
            for peer, tag in settings:
                rows = record[f"{peer}/{tag}"]
                assert rows["runs"].keys() == expected.keys()
                signatures = {}
                for key, answer in expected.items():
                    mark, stamp = receipt(group, rows, key, peer, tag)
                    signatures[key] = (mark, stamp)
                    total["comparisons"] += 1
                    if tag is None:
                        # Two observers, no mark. The junction reports only
                        # its own number of receipts before its first issue.
                        if peer == 0:
                            row = rows["runs"][key]
                            words = BASE["joined"]([rows["prefix"], *row["before"], *row["after"]])
                            tape = bytes.fromhex(words[str(sites[2])])
                            count = next(i for i, b in enumerate(tape) if b < 3)
                            assert decision(stamp, count) == answer
                            total["joint"] += 1
                    elif tag == 1:
                        assert decision(mark, stamp) == answer
                        total["one receipt", answer] += 1
                a, b, mixed, off = (signatures[k] for k in expected)
                assert off == b
                if tag is None:
                    assert {a[0], b[0], mixed[0]} == {0}
                    assert (a[1], b[1], mixed[1]) == {
                        0: (0, 1, 1), 2: (1, 1, 2)
                    }.get(peer, (0, 0, 0))
                else:
                    assert (a[1], b[1], mixed[1]) == (1, 1, 2)
                    assert (a[0], b[0], mixed[0]) == {
                        2: (1, 1, 1), 3: (1, 0, 1)
                    }.get(tag, (0, 1, 1))
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
