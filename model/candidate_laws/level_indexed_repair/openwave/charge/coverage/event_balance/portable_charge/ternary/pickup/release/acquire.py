"""Free clearance of matched holdings on three complete Level 0 preparations."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "acquire.py"))
LAB = R["LAB"]


def trial(cold, ids, a, b, reverse):
    money = []
    for u, k in ((0, a), (8, b)):
        for j in range(3):
            money.append(u if j < k else int(cold.near[u, (cold.hand[u] + j) % 3]))
    bank = R["reserve"](cold, money)
    for u, k in ((0, a), (8, b)):
        assert R["configure"](bank, u, k) == money[:3]
        money = money[3:]
    assert not bank.remaining
    start = R["date"](bank)
    assert sum(int(bank.stock[u]) - 1 for u in ids) == 6
    bank.advance(reverse=reverse)
    assert bank.settled and all(bank.stock[u] == 1 for u in ids)
    return {
        "words": R["changes"](bank, ids, start),
        "prices": R["TERNARY"]["panel"](bank, ids),
    }


def acquire():
    result = {}
    for m, (p, _) in R["PARENT"]["PLACEMENTS"].items():
        cold = (
            LAB["native_open"](5007, False)
            if p == 1
            else LAB["Settlement"](
                LAB["prepare"](0, placement=p, seed=5007, stock=4)
            ).advance()
        )
        assert cold.a.fallback_collector == m
        ids = [u for u in range(40) if cold.a.active[u]]
        result[str(m)] = {}
        for a, b in product(range(4), repeat=2):
            case = trial(cold, ids, a, b, False)
            assert case == trial(cold, ids, a, b, True)
            result[str(m)][f"{a}/{b}"] = case
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "receipts.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("48 freely cleared cuts matched under both work orders.")
