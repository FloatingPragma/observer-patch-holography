"""Prediction for direct B, the third match after concealing the opening cut."""

from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "predict.py"))
READ = LAB["READ"]


def study():
    chart = READ["calibration"]()
    held, cursor, _, _ = READ["pulse"](chart, {25}, 0)
    for _ in range(27):
        READ["admission"](chart, held, cursor, LAB["W"])
    b, y = LAB["prepared"](chart, 2)
    assert b == held and {u for u in b if (cursor[u]-y[u]) % 3} == {25, 30}
    active = sorted(u for u in held if held[u])
    origin = held, cursor
    singles = {(3, u): LAB["route"](chart, origin, u) for u in chart}
    pairs = {(3, u, v): Counter(LAB["route"](chart, origin, u, v))
             for u, v in combinations_with_replacement(active, 2)}
    return singles, pairs


def check(singles, pairs):
    assert sum(map(len, singles.values())) == 431
    assert sum(x.total() for x in pairs.values()) == 36052
    payload = ([(u, singles[3, u]) for _, u in sorted(singles)],
               [(u, v, LAB["entries"](pairs[3, u, v])) for _, u, v in sorted(pairs)])
    return sha256(LAB["LAB"]["PEER"]["encode"](payload)).hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(*study()))
