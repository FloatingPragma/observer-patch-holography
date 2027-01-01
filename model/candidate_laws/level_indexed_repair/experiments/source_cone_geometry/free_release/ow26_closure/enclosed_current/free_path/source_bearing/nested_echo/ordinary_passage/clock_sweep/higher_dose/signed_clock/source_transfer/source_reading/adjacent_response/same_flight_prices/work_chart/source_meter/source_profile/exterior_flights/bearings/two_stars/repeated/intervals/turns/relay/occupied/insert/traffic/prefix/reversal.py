"""Match three pairs of incoming records at 33 and 35 to the issues at 52."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def verify(panel, early):
    row = panel["arms"]["early-full" if early else "late-full"]
    w = {u: bytes.fromhex(row["words"][str(u)]) for u in (33, 35, 52)}
    assert panel["roster"]["52"][0][1:] == [35, 33]
    assert panel["roster"]["35"][1][1] == panel["roster"]["33"][1][1] == 52
    assert [w[52][i-1:j] for i, j in ((120, 122), (183, 184), (246, 248))] == [
        bytes((2, 0, 1)), bytes((1, 2)), bytes((2, 0, 1))]
    for u, door, send, base, initial in (
            (33, 2, (120, 184, 246), 127+early, 107),
            (35, 1, (122, 183, 248), 135, 96)):
        ends = [base+67*j for j in range(3)]
        assert len({w[u][n-5:n+5] for n in ends}) == 1
        for j, (i, n) in enumerate(zip(send, ends, strict=True)):
            assert w[u][n-2:n+1] == bytes((3, 4, 5))
            assert w[52][i-1] == door and w[52][:i].count(door) == w[u][:n].count(4)
            credit = panel["opening"][str(u)][2]+sum(c >= 3 for c in w[u][:n])
            assert credit == initial+31*j
        spans = [w[u][a:b] for a, b in zip(ends, ends[1:])]
        counts = [tuple(span.count(c) for c in range(6)) for span in spans]
        pair = [(12, 12, 12, 12, 10, 9), (12, 12, 12, 12, 11, 8)]
        assert counts == (pair if u == 35 else pair[::-1])


def check():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    for panel in old.values():
        for early in (True, False):
            verify(panel, early)
    return len(old)*2, 31, 36


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
