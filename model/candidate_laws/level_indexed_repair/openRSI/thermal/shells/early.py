"""Test EARLY_PLAN directly at 8 and independently by the signed payment order."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "boundaries.py"))
F = run_path(str(HERE / "fronts.py"))
P = run_path(str(HERE.parent / "past_93.py"))
R = F["R"]
DIGEST = "2077aba603fc6eb09811be545be8f0c1411d0d52574b001e68a13be87684f705"


def read():
    return R["read"](HERE / "early.json.gz", DIGEST)


def check():
    old = {tuple(k): rows for k, *rows in F["read"]()}
    panels = read()
    assert len(panels) == 2
    n = kept = 0
    for rev, (key, *rows) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        assert [r[0] for r in rows] == sorted(set(range(8)) | set(range(0, 1041, 104)))
        for x, starts, opening, raw, (words, ends) in rows:
            assert starts == [121, 122] and opening == [363, 121]
            assert (
                F["H"]["regenerate"](True, rev, 0, (x, 1040 - x, 0, 0, -1))[1] == words
            )
            books = P["decode"](words, rev)
            marks = B["propagate"](books, B["payments"](books))
            assert [marks[19], marks[40]] == F["clip"](ends, starts)
            assert books[8][:5] == [3, -19, 3, -21, 3]
            assert [pos for pos, _ in raw] == [1, 3, 5]
            known = [m for _, m in raw]
            assert [max(0, m - 122) for m in known] == marks[8][:3]
            assert [int(m > 122) for m in known] == [0, int(x <= 2), int(x <= 5)]
            assert known == [121, 123 if x <= 2 else 121, 123 if x <= 5 else 121]
            if x % 104 == 0:
                assert old[tuple(key)][x // 104][:3] == [
                    [3, x, 10, 1040 - x],
                    starts,
                    [words, ends],
                ]
                kept += 1
            else:
                n += 1
        # At both thresholds exactly the targeted reading changes.
        for x, t in ((2, 1), (5, 2)):
            assert [
                i
                for i, (a, b) in enumerate(zip(rows[x][3], rows[x + 1][3], strict=True))
                if a != b
            ] == [t]
    assert (n, kept) == (14, 22)
    print("At 8 all 42 new and 66 reference marks agree, thresholds 2 and 5.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
