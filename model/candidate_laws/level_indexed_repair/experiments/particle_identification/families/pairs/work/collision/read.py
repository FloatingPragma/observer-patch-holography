"""Check bilateral collision books, two local credits and the common outgoing work."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def ledger(frame, roster):
    issues, receipts = Counter(), Counter()
    for key, raw in frame.items():
        u = int(key)
        for word in bytes.fromhex(raw):
            mark, code = divmod(word, 8)
            assert code < 6
            if code < 3:
                issues[u, roster[key]["doors"][code], mark] += 1
            else:
                receipts[roster[key]["incoming"][code - 3], u, mark] += 1
    assert issues == receipts
    return issues


def tickets(path, mark):
    return Counter((u, v, mark) for u, v in zip(path, path[1:]))


def run():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    probe, paths, payee = d["probe"], d["firstPaths"], d["payee"]
    receiver = probe[0]
    assert len(probe) == len(set(probe)) == 4
    assert [p[0] for p in paths] == d["wells"]
    assert len({p[-2] for p in paths}) == 1 and all(p[-1] == receiver for p in paths)
    assert not set(probe[1:]).intersection(u for path in paths for u in path)
    assert payee not in probe and payee not in {u for p in paths for u in p}
    results = {}
    for key, row in d["rows"].items():
        pr, setting, mode, raw_j = key.split("/")
        roster, j = d["rosters"][int(pr)], int(raw_j)
        i = int(mode[-1]) // 2 if mode != "blank" else None
        deposit_mark = (1 << i) if i is not None and setting != "erased" else 0
        probe_mark = (
            (1 << ((j + int(setting == "cycled")) % 3))
            if j < 3 and setting != "erased"
            else 0
        )
        assert ledger(row["deposit"], roster) == (
            tickets(paths[i], deposit_mark) if i is not None else Counter()
        )
        expected = tickets(probe[: j + 2][::-1], probe_mark) if j < 3 else Counter()
        if i is not None and j < 3:
            expected[receiver, payee, deposit_mark | probe_mark] += 1
        assert ledger(row["collision"], roster) == expected
        vwords = bytes.fromhex(row["receiver"])
        incoming = [w for w in vwords if w % 8 >= 3]
        assert [w // 8 for w in incoming] == (
            ([deposit_mark] if i is not None else []) + ([probe_mark] if j < 3 else [])
        )
        assert all(w % 8 < 6 for w in incoming)
        out = bytes.fromhex(row["payee"])
        assert out == bytes.fromhex(row["collision"].get(str(payee), ""))
        if mode.startswith("standard"):
            assert row == d["rows"][f"{pr}/{setting}/{mode[-1]}/{j}"]
        if mode in ("0", "2", "4") and j < 3:
            assert len(out) == 1 and vwords[:2] == bytes(incoming) and len(vwords) == 3
            source_tag, probe_tag, remaining = (w // 8 for w in vwords)
            assert remaining == (source_tag | probe_tag) == out[0] // 8
            results[int(pr), setting, i, j] = (
                len(out),
                int(remaining.bit_count() == 1),
            )
        elif i is None or j == 3:
            assert not out and len(vwords) == len(incoming)
    assert len(d["rows"]) == 168 and len(results) == 54
    for setting in ("coded", "cycled", "erased"):
        tables = []
        for pr in range(2):
            gate = [[results[pr, setting, i, j][1] for j in range(3)] for i in range(3)]
            assert gate == [
                [
                    int(setting != "erased" and i == (j + int(setting == "cycled")) % 3)
                    for j in range(3)
                ]
                for i in range(3)
            ]
            assert all(
                results[pr, setting, i, j][0] == 1 for i in range(3) for j in range(3)
            )
            tables.append(gate)
        assert tables[0] == tables[1]
        print(
            setting,
            "single-bit decisions",
            tables[0],
            "one payment on each of nine pairings",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
