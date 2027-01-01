"""Register 69 with 96 after adding one more unit at 75 on fifteen trials."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "addition.py"))
NAMES = "base 0 17 23 40 63 73 102 119 137 164 176 178 209 211".split()


def acquire():
    s = run_path(str(HERE.parents[1] / "acquire.py"))
    n = s["NATIVE"]
    arm = s["SOURCE"]["A"]
    source = n["SOURCE"][arm]
    plans = A["EXTRA"]["orders"](source["start"])
    menu = {k: plans[k] + ((None, 54, 1), (None, 75, 1)) for k in NAMES}
    for changes in menu.values():
        for _, u, _ in changes:
            source["collar"]["grants"].setdefault(str(u), 0)
    rows = {}
    for reverse in (False, True):
        batch = n["record"](
            reverse, False, readers=(96, 69), transfers=menu, arms=(arm,)
        )[arm]
        assert batch.keys() == menu.keys()
        for k, entry in batch.items():
            marks = entry.pop("front")
            pair = [entry, {"96-69": marks}]
            assert rows.setdefault(k, pair) == pair
    A["EXTRA"]["archive"]("seventeen", rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    acquire()
