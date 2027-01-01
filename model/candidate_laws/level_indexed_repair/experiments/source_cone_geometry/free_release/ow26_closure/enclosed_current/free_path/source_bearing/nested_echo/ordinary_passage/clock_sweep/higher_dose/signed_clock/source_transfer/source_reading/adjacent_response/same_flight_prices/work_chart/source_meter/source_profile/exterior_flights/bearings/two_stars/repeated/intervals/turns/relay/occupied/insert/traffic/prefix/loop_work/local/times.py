"""Apply the two previously proposed observer comparisons to the new full lists."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE.parents[1] / "issue_pair/reverse/vary.py"))
R = V["D"]["B"]["R"]


def trials(data):
    left, right = data.values()
    assert left == right
    roster = next(V["D"]["B"]["panel"]())[0]
    for e in (0, 1):
        for label, rec in left[f"48/{e}"]["arms"].items():
            yield roster, e, label, rec["all"]


def check(data):
    counts = [0, 0]
    for roster, e, label, row in trials(data):
        for j, d in enumerate([0, V["U"]-1]):
            counts[j] += V["solve"](roster, e, row, d)
    assert counts == [1386072, 1386072]
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(run_path(str(HERE / "read.py"))["data"]()))
