"""Audit the patch exposures including the retrospective phase comparison."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "weigh.py"))
strip = run_path(str(HERE / "listen.py"))["strip"]
tape, tickets = LAB["tape"], LAB["tickets"]
NATIVE = (41, 43, 93)


def check():
    source, roster, sink, _, _ = LAB["PRE"]["setup"]("202/2026", 3, 96)
    for h, doors in LAB["EXTRA"].items():
        assert h not in roster
        roster[h] = [doors, sorted(doors)]
    assert roster[11][1] == [2, 22, 24] and roster[24][0] == [13, 11, 43]
    original = LAB["load"](HERE / "paired.json.gz")
    data = LAB["load"](HERE / "capture.json.gz")
    assert set(data) == {"/".join(map(str, p)) for p in permutations(NATIVE)}
    ties, phases = Counter(), Counter()
    failures = direct = 0
    for name, panel in data.items():
        order = tuple(map(int, name.split("/")))
        roster[64] = [roster[64][0], order]
        assert panel["source"] == source | {"64": bytes([3+order.index(41)]).hex()}
        tickets(panel["source"], roster, sink)
        assert set(panel["trials"]) == (set(original) if order == NATIVE else {"77"})
        for key, trial in panel["trials"].items():
            assert trial["prep"] == [strip(p) for p in original[key]["prep"]]
            for prep in trial["prep"]:
                tickets(prep, roster, sink)
            lefts = (2, 103) if "/" in key else (2, 103, 43)
            assert set(trial) == {"prep"} | {f"{i}/{j}" for i in lefts for j in (45, 93)}
            for right in (45, 93):
                for left in lefts:
                    row = trial[f"{left}/{right}"]
                    witness = tape(row["clock"], 11)[0]
                    assert witness in (4, 5)
                    phase = int(witness == 4)
                    raw, counts, prefix, prices = LAB["compare"](
                        row, 64, 43, 93, 41, phase, roster, sink)
                    phases[phase] += 1
                    assert counts[0]-counts[1] == prices[0]-prices[1]
                    failed = raw[0]-raw[1] != prices[0]-prices[1]
                    assert failed == (order[1] == 41)
                    failures += failed
                    if order == NATIVE and counts == (2, 2):
                        assert prefix.hex() == "0302030405"
                        ties[prices] += 1
                    assert row["flight"] == (strip(original[key]["free"]) if left == 2 else {})
                    tickets(row["flight"], roster, sink)
                    assert prices == (1 + (left == 103), 1 + (right == 45))
                    if left == 2:
                        flight_prices = prices
                        assert tape(row["clock"], 24)[0] == 0
                    elif left == 43:
                        assert flight_prices == prices
                        assert tape(row["clock"], 24)[0] == 2
                        direct += 1
    assert phases == {0: 478, 1: 1090} and failures == 12
    assert ties == {(1, 1): 376, (2, 2): 163}
    assert direct == 280
    print(phases.total(), "price pairs,", direct, "matched direct deposits")
    return phases, ties


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
