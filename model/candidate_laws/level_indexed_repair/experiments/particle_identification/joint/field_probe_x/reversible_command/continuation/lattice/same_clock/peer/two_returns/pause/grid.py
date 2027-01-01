"""Direct flight assignments and exact delay requirements on the same releases."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "clock_budget.py"))
PAUSE = run_path(str(HERE / "levels.py"))


def grid_words(records, p, n, phases):
    """For each program, retain only the six query positions per contact."""
    words = []
    for k, run in enumerate(records):
        book = bytes.fromhex(run["words"][str(p)])
        groups = book.split(bytes(range(3)))[57:193]
        assert len(groups) == 136 and groups == groups[:8] * 17
        answers = {}
        for j, intake in enumerate(groups[:8]):
            for code, phase in enumerate(phases):
                assert phase % 2 == 0
                answers[n*j + phase//2] = code if code < 3 or code in intake else 6
        assert len(answers) == 48
        if k >= 4:
            assert answers == words[k % 4]
        words.append(answers)
    return words


def lags(words, n):
    # The first eight contacts and the next forty contain both questions
    # at every lag through 40*N. The longer check uses 128*N instead.
    period = 8*n
    for k, left in enumerate(words[:4]):
        for r, right in enumerate(words[:4]):
            differences = {(j-i) % period for i, a in left.items()
                           for j, b in right.items() if a != b}
            assert differences == set(range(int(k == r), period))
    # A finite Fourier clock can answer the same queries. Leave unqueried
    # positions free and compare every collision on the queried positions.
    m = len(words)
    answer = {}
    for k, word in enumerate(words):
        for j, code in word.items():
            assert answer.setdefault((j*m+k) % (period*m), code) == code
    assert len(answer) == 48*m
    return period*m


def check():
    results = {}
    for sites, chart, records in PAUSE["series"]():
        p = sites[0]
        counts = []
        for run in records:
            counts.append(CLOCK["audit"]({"sites": sites}, chart, run,
                                          contacts=192, start=57))
        assert len(counts) == 17 and all(row[:2] == (384, 0) for row in counts)
        sizes = []
        for period, phases, flight in CLOCK["GRIDS"]:
            n = period//2
            assert flight in (1, 2) and period == 2*n
            words = grid_words(records, p, n, phases)
            sizes.append(lags(words, n))
        results[p] = tuple(sizes), sum(row[2] for row in counts)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
