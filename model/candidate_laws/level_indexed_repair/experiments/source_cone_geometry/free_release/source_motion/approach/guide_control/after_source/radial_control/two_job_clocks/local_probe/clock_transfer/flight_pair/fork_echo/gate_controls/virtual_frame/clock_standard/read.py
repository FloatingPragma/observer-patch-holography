"""Check transmitted third-count markers against independent receiving clocks."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))
load = T["CLOCK"]["ECHO"]["load"]


def restore(base, packed):
    bits = bytes.fromhex(packed)
    assert len(bits) == (len(base) + 7) // 8
    return bytes(w + 128 * ((bits[j // 8] >> (j % 8)) & 1) for j, w in enumerate(base))


def main():
    archives = {
        mode: load(HERE / f"mark-{mode}.json.gz")
        for mode in ("F77", "X77", "F78", "closed")
    }
    reading = Counter()
    for key, table, donors, ends, _, book, roster in T["books"]():
        _, pages, signed, issues = table
        k, f, x = donors
        o, y, station = ends
        (w,) = (h for h in pages if h % 10**6 == 788049)
        wstart = len(bytes.fromhex(book["prior"][str(w)]))
        wports = roster[str(w)]["incoming"]
        raw = bytes.fromhex(book["words"][str(w)])
        assert len(raw) == 306 and all(3 <= entry % 8 < 6 for entry in raw)
        senders = [wports[entry % 8 - 3] for entry in raw]
        assert senders[:152] == [x, f] * 76
        assert senders[152:] == [x, f] * 77
        for h in donors:
            turns = issues[h]
            cycle = [signed[t][0] for t in turns[:3]]
            assert len(set(cycle)) == 3
            assert [signed[t][0] for t in turns] == cycle * 153
        for mode, data in archives.items():
            assert data[key].keys() == book["words"].keys()
            fresh = {
                int(h): bytes.fromhex(book["prior"][h])
                + restore(bytes.fromhex(book["words"][h]), bs)
                for h, bs in data[key].items()
            }

            def marked(t):
                return bool(fresh[t[0]][t[1] - 1] & 128)

            for emission, receipt in signed.items():
                assert marked(emission) == marked(receipt)
            if mode == "closed":
                assert all(
                    not any(entry & 128 for entry in ws) for ws in fresh.values()
                )
                continue
            home = x if mode == "X77" else f
            primary = station if home == x else y
            after = 77 if mode == "F78" else 76
            assert [marked(t) for t in issues[home]] == [False] * (3 * after) + [
                True
            ] * (459 - 3 * after)
            # W and the primary have independent counts; check the actual
            # first directly marked receipt at each on this locally opened turn.
            for to, j in ((w, 2 * after + 1 + int(home == f)), (primary, after + 1)):
                events = [signed[t] for t in issues[home] if signed[t][0] == to]
                marked_first = next(t for t in events if marked(t))
                if to == w:
                    assert marked_first == (w, wstart + j)
                    assert not any(
                        entry & 128 for entry in fresh[w][wstart : wstart + j - 1]
                    )
                else:
                    assert marked_first == events[j - 1]
                reading[mode, to == w, j] += 1
    assert sorted(reading.values()) == [32] * 6
    print("Three-dose code on 32 preparations and closed control:", dict(reading))
    print("Held 154 W receipts per preparation, 4,928 checked in total.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
