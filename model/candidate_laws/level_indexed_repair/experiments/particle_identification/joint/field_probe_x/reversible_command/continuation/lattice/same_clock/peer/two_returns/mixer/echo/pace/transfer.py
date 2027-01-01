"""Keep the ordinary FS calibration and compare two other registered readers."""
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PACE = run_path(str(HERE / "read.py"))
GAP = run_path(str(HERE / "gap.py"))
SOURCE = run_path(str(HERE.parents[2] / "orbit/source/read.py"))


def predict(word, ports, sender, leaf, by_date):
    """Forecast the mark on every outgoing payment in scope, before reading the leaf."""
    outgoing, incoming = ports
    trigger = 3 + incoming.index(sender)
    target = outgoing.index(leaf)
    count = j = 0
    expected = {}
    for c in word:
        if c == trigger:
            count += 1
        if c == target:
            j += 1
            if 29 <= count <= 156:
                expected[j] = by_date[count], count
    return expected


def check(timing=True):
    counts = Counter()
    for name in ("books", "slow"):
        data = Path(SOURCE["__file__"]).with_name(name + ".json.gz")
        laws = SOURCE["archive"](data, SOURCE["DIGESTS"][name])
        for lab, ref in zip(laws, PACE["archive"]("books"), strict=True):
            assert lab["sites"] == ref["sites"]
            sites = lab["sites"]
            p, h, d, s, x, f, y = sites
            arm, reader = (f, y) if name == "books" else (s, x)
            chart = {int(k): v for k, v in lab["chart"].items()}
            scale = PACE["scale"](bytes.fromhex(ref["runs"]["FS112"]["words"][str(h)]))
            by_date = {k: m for m, k in scale.items()}
            if name == "books":
                a, b = (lab["runs"]["00" + tag] for tag in ("four", "free"))
                assert a["words"][str(y)] == b["words"][str(y)]
                assert (a["marks"][0][23], b["marks"][0][23]) == (55, 61)
                assert (scale[55], scale[61]) == (29, 32)
            else:
                a, b = (lab["runs"]["00slow" + digit] for digit in "01")
                dates = tuple(scale[r["marks"][0][12]] for r in (a, b))
                assert dates == ((33, 32) if x == 662830 else (32, 31))
            for key, run in lab["runs"].items():
                books = {int(k): bytes.fromhex(w) for k, w in run["words"].items()}
                expected = predict(books[arm], chart[arm], p, reader, by_date)
                marks = run["marks"][0]
                observed = PACE["read_y"](marks, scale)
                assert expected == {j: (marks[j - 1], k) for j, k in observed.items()}
                assert PACE["scale"](books[h]) == scale
                counts[name] += len(expected)
                counts["runs"] += 1
                counts["misses"] += sum(
                    52 * (m + 10) // 113 != k for m, k in expected.values()
                )
                witness = name == "books" and key == "00home" and p == 1728332
                if timing or witness:
                    sent, receipts = PACE["LINKS"]["match"](chart, books)
                    assert len(marks) == len(receipts[reader])
                    assert all(u == arm for (u, _), (v, _) in sent.items() if v == reader)
                if witness:
                    GAP["matched"](sites, chart, books, sent, [
                        (p, 34, 93, "50123450", "4520145", "4512345"),
                        (d, 106, 87, "12345012", "3451204", "245014"),
                        (d, 85, 31, "12345012", "24501234", "145204"),
                    ])
                    counts["witness"] += 1
                if timing:
                    counts["deliveries"] += PACE["flights"](
                        sites, chart, books, sent, receipts, expected, reader=reader
                    )
    assert counts["witness"] == 1
    assert counts["runs"] == 288 and counts["misses"] == 4316
    assert (counts["books"], counts["slow"]) == (25248, 1536)
    if timing:
        assert counts["deliveries"] == 5615711
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
