"""Compare F's measured delay to recorded Level 4 outputs, with a supplied encoding."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE / "read.py"))
RAILS = run_path(str(HERE.parent / "rails/check.py"))
PASS, H, X = [RAILS[k] for k in ("PASS", "H", "X")]


def check():
    from opening import prepare

    mesh = prepare(4, stock=1)
    books = RAILS["check"](mesh, RAILS["QUIET"])
    decoder = {RAILS["encode"](v): v for v in LIVE["TURN"]}

    def read(book):
        return decoder[tuple((3, 7).index(word[0] // 8) for word in book)]

    programs = [(PASS, PASS), (H, PASS), (H, H)]
    results = Counter()
    for _, _, pairs, pulse in LIVE["source_words"]():
        if pulse is None:
            continue
        codes = {j: v for _, j, v, _ in LIVE["dates"](pairs)}
        for i in LIVE["SHARP"]:
            sample = list(LIVE["keep"](LIVE["dates"](pairs), i))
            assert len(sample) == 8
            runs = [[books[v, x, y] for _, _, v in sample] for x, y in programs]
            for n, rows in enumerate(runs):
                for (_, j, _), row in zip(sample, rows, strict=True):
                    assert read(row) == codes[j + 2 * n]
            assert runs[0] == runs[2]
            if i == 4:
                reference = [Counter(b[:2] for b in rows) for rows in runs]
                assert reference[0] == reference[1] == reference[2]
                assert sorted(reference[0].values()) == [2, 3, 3]
                high = [sum(b[2][0] // 8 == 7 for b in rows) for rows in runs]
                assert high == [6, 4, 6]
                same = [
                    sum(b[2] == a[2] for a, b in zip(runs[0], rows, strict=True))
                    for rows in runs
                ]
                assert same == [8, 2, 8]
                control = [books[v, X, PASS] for _, _, v in sample]
                assert [b[:2] for b in control] == [b[:2] for b in runs[1]]
                assert [b[2] for b in control] == [b[2] for b in runs[0]]
            results[i] += 1
    assert results == {i: 256 for i in LIVE["SHARP"]}
    print("Source books per setting", dict(results))
    print("2494 high, same as unturned", high, same)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
