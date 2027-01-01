"""Register four pairs on the purchases with an additional unit at 54."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXTRA = run_path(str(HERE / "extra.py"))
PAIRS = ((170, 131), (96, 131), (96, 69))


def acquire():
    s = run_path(str(HERE.parents[1] / "acquire.py"))
    n = s["NATIVE"]
    arm = s["SOURCE"]["A"]
    source = n["SOURCE"][arm]
    grants = EXTRA["orders"](source["start"])
    grants = {k: plan + ((None, 54, 1),) for k, plan in grants.items()}
    for k in grants:
        if k != "base":
            source["collar"]["grants"].setdefault(k, 0)
    rows = {}
    more = {}
    for u, v in (*PAIRS, (48, 69)):
        for reverse in (False, True):
            batch = n["record"](
                reverse, False, readers=(u, v), transfers=grants, arms=(arm,)
            )[arm]
            assert batch.keys() == grants.keys()
            for key, entry in batch.items():
                marks = entry.pop("front")
                before, regs = rows.setdefault(key, [entry, {}])
                assert before == entry
                if u == 48:
                    assert more.setdefault(key, marks) == marks
                else:
                    assert regs.setdefault(f"{u}-{v}", marks) == marks
            print(u, v, reverse, len(rows), flush=True)
    EXTRA["archive"]("addition", rows)
    EXTRA["archive"]("early", more)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    acquire()
