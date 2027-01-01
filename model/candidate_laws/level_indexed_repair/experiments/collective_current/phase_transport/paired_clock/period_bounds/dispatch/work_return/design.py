"""One legal complete command per reply. No returns enter the design."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "paired_tours/design.py"))
BILLS = D["CLOCK"] / "peer/bills"
READ = run_path(str(BILLS / "read.py"))
M, R = READ["M"], READ["R"]
N, W, P, Z = CREW = R["LAB"]["CREW"]
BUYERS = READ["BUYERS"]
PAIRS = ((32670748, 32670725), (32670744, 32670723))
GRID = tuple("".join(row) for row in combinations("123456", 4))
LABELS = ("5/1", "6/-1")


def command(s):
    goal = R["BY_READING"][s]
    a, b = next(p for p in D["WORDS"] if D["advance"](R["BEGIN"], p) == goal)
    stem = "".join(k + "N"*6 for k in (a, b, b))
    for reset in R["ADJUST"]:
        t = R["BEGIN"]
        for k in stem + reset:
            t = R["S"]["step"](t, k)[0]
        if t == goal:
            return stem + reset
    raise AssertionError(s)


def code(bill):
    return "".join(str(j+1) for j, paid in enumerate(bill) if paid)


def forecast(key):
    return (8 - int("1" in key and "2" in key), 7 - int("6" in key))
