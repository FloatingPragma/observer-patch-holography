"""Check every scope-limited deposit and decode only quiet versus click at 0."""

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(
    str(HERE.parents[1] / "charge_profile/shared_reference/read.py")
)["check_books"]
GATES = (0, 8, 16)
HUB, OUT, CLOSE = 5, 0, 3
MASKS = ["".join(map(str, m)) for m in product(range(2), repeat=3)]


def measure():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        panels = json.load(f)
    results = []
    for panel in panels:
        raw = panel["doors"]
        doors = {int(k): v for k, v in raw.items()} if isinstance(raw, dict) else raw
        priority = panel["priority"]
        sources = panel["senders"]
        assert len(set(sources)) == 3 and set(doors[HUB]) == set(GATES)
        result = {}
        assert len(panel["shots"]) == 20
        for tag, row in panel["shots"].items():
            dose = tuple(map(int, tag))
            assert len(dose) == 3 and sum(dose) <= 3
            prep = CHECK(row["prep"], doors, priority)
            assert sum(prep.values()) == 3 * sum(dose)
            for src, g, n in zip(sources, GATES, dose, strict=True):
                assert set(doors[src]) & set(GATES) == {g}
                assert all(prep[src, v] == n for v in doors[src])
            quiet = {}
            assert set(row["settings"]) == set(MASKS)
            for mask, win in row["settings"].items():
                entering = CHECK(win["capture"], doors, priority)
                assert entering == Counter(
                    {
                        (g, HUB): 1
                        for g, n, b in zip(GATES, dose, mask, strict=True)
                        if n and b == "1"
                    }
                )
                answer = CHECK(win["answer"], doors, priority)
                assert all(answer[CLOSE, v] == 1 for v in doors[CLOSE])
                assert answer[HUB, OUT] == int(bool(entering)) and sum(
                    answer.values()
                ) == 3 + int(bool(entering))
                word = bytes.fromhex(win["answer"][str(OUT)])
                assert all(3 <= byte < 6 for byte in word)
                readers = [priority[OUT][byte - 3] for byte in word]
                assert readers in ([CLOSE], [HUB, CLOSE])
                before = sum(
                    len(bytes.fromhex(w.get(str(OUT), "")))
                    for w in (row["prep"], win["capture"])
                )
                assert win["marks"] == [before, before + len(readers)]
                quiet[mask] = int(readers == [CLOSE])
            # Uniform half-gates; taking the union of two independent half-gate
            # schedules gives 3^k occurrences of a mask with k open gates.
            fhalf = F(sum(quiet.values()), 8)
            fquarter = F(sum(3 ** m.count("1") * q for m, q in quiet.items()), 64)
            occupied = sum(n > 0 for n in dose)
            assert (fhalf, fquarter) == (F(1, 2) ** occupied, F(1, 4) ** occupied)
            result[tag] = [str(fhalf), str(fquarter)]
        results.append(result)
    assert len(results) == 2 and results[0] == results[1]
    r = results[0]

    def row(key):
        return list(map(F, r[key]))

    mixture = [(a + 2 * b) / 3 for a, b in zip(row("100"), row("111"))]
    assert mixture == [F(1, 4), F(3, 32)] and row("110") == [F(1, 4), F(1, 16)]
    assert row("300") == row("100")
    return dict(windows=320, quietByDose=r, mixedOneAndThree=list(map(str, mixture)))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    out = json.dumps(measure(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(out)
    assert path.read_text() == out
    print(
        "Verified 320 binary reports, a mixed-count ambiguity and the unresolved shared-gate control."
    )
