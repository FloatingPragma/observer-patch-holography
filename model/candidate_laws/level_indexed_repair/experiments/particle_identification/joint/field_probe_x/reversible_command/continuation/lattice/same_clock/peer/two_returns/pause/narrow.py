"""Read the seventeenth grant and test all clock shifts in NARROW.md."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LEVELS = run_path(str(HERE / "levels.py"))
BOOK = HERE / "seventeen.json.gz"
SHA = "a2c15506b3cdf2c625b64783f31f04821a6c47931c4be9937b2878fc3f4c66ac"


def shifts():
    """Enumerate necessary conditions at the least occupied width."""
    flight = run_path(str(HERE / "flight.py"))
    sizes = Counter()
    for n, phases, twice in flight["candidates"](102):
        if twice % 2:
            continue
        d = twice // 2
        assert {(p + k*d) % n for p in phases for k in range(17)} == set(range(n))
        assert {(p + 17*d) % n for p in phases} == set(phases)
        assert d % 6 == 0
        sizes[d // 6] += 1
    assert sizes == {1: 221, 2: 142, 3: 84, 4: 45, 5: 20, 6: 6, 7: 1}
    return sorted(sizes)


def check(native=False):
    data = LEVELS["LAB"]["archive"](BOOK, SHA)
    if native:
        runs = run_path(str(HERE / "acquire.py"))["acquire"]([17])
        assert json.loads(json.dumps(runs)) == data
    steps = shifts()
    counts = {}
    for trial, (sites, chart, prior) in zip(data, LEVELS["series"](), strict=True):
        assert trial["sites"] == sites and set(trial["runs"]) == {"17"}
        local = {int(u): v for u, v in trial["chart"].items()}
        assert all(chart[u] == v for u, v in local.items())
        p, h, _, s, _, f, _ = sites
        run = trial["runs"]["17"]
        grants = {2 + 3*i: f for i in range(17)}
        observed = LEVELS["LAB"]["replay"](local, sites, run, grants)[-48:]
        # Independently group P's intakes by H receipts through contact 104.
        ids = local[p][1]
        answer = []
        intake = set()
        for code in bytes.fromhex(run["words"][str(p)]):
            if code < 3 and intake:
                assert h in intake
                answer.append((int(s in intake), int(f in intake)))
                intake.clear()
                if len(answer) == 104:
                    break
            if code >= 3:
                intake.add(ids[code-3])
        assert tuple(answer[56:104]) == observed and len(observed) == 48
        free = LEVELS["pairs"](prior[0], chart, sites)
        expected = tuple((free[j][0], free[j+1][1]) for j in range(48))
        assert observed == expected
        slow = [sum(w[0] != free[j+k][0] for j, w in enumerate(observed)) for k in steps]
        joint = [sum(w != free[j+k] for j, w in enumerate(observed)) for k in steps]
        assert slow == [36, 24, 12, 36, 12, 24, 36]
        assert joint == [36, 30, 30, 48, 12, 42, 42]
        counts[p] = len(observed), min(joint)
    return counts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Use --native to repeat the two releases.")
    print(check(native=bool(sys.argv[1:])))
