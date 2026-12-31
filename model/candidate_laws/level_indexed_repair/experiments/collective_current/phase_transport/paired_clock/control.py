"""Test the minimum balanced release against the very same pulse on a blank."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path


BOUND = run_path(str(Path(__file__).with_name("release.py")))
REST = BOUND["REST"]
MOVING = ({0, 1}, {1, 2}, {1, 2}, {0, 1})
FIXED = (5, 6, 7, 6)
NEGATIVE = ({-4, -3, -1}, {-4, -3, -1}, {-5, -3, -2}, {-5, -4, -1})


def single(t, x, sign=1):
    return next(iter(BOUND["depart"](x, t, sign)))


def stripes():
    """Certify the transient, the three invariant sets and the two joint cycles."""
    for t in range(4):
        u = (t+1) % 4
        rows = set(range(8))
        for k in range(t, t+8):
            rows = {single(k, (0, y))[1] % 8 for y in rows}
        assert rows == MOVING[t] | {FIXED[t]}
        assert {single(t, (0, y))[1] % 8 for y in MOVING[t]} == MOVING[u]
        fixed, = [x for x in REST[t] if x[1] % 8 == FIXED[t]]
        assert REST[u][single(t, fixed)] and single(t, fixed)[1] % 8 == FIXED[u]
        assert {single(t, (0, y), -1)[1] for y in NEGATIVE[t]} == NEGATIVE[u]
    catalogue = run_path(str(Path(__file__).with_name("catalogue.py")))
    assert catalogue["cycles"](BOUND["TABLE"], 1) == {
        ((1, 6),): (4, 0, 0), ((1, 2),): (8, -3, 0)}


def step(t, state):
    result = Counter()
    for x, n in state.items():
        result.update(BOUND["depart"](x, t, n))
    return Counter({x: n for x, n in result.items() if n})


def pool(t, deficits):
    """First routes touching Q or the negative-only comparison by step eight."""
    negative = Counter()
    negative.subtract(deficits)
    targets = []
    for h in range(9):
        targets.append(set(REST[(t+h) % 4]) | set(negative))
        if h < 8:
            negative = step(t+h, negative)
    assert sorted(negative.values()) == [-1, -1]
    assert all(y in NEGATIVE[t] for x, y in negative)

    sites = targets.pop()
    for k in reversed(range(t, t+8)):
        prior = targets.pop()
        for x in sites:
            for delta in BOUND["STEP"]:
                y = BOUND["ADD"](x, delta, 2*(k % 2)-1)
                if single(k, y) == x:
                    prior.add(y)
        sites = prior
    return sorted(sites.difference(deficits))


def compare(t, deficits, additions):
    blank = Counter(additions)
    blank.subtract(deficits)
    loaded = blank.copy()
    loaded.update(REST[t])
    for h in range(25):
        phase = (t+h) % 4
        if h == 8:
            if sum((loaded - REST[t]).values()) < 2:
                return "loss"
            assert loaded.total() == 2 and loaded == +loaded
        if h >= 16 and len(loaded) == 1:
            x, = loaded
            assert phase == 1 and x[1] % 8 in (2, 6)
            if x[1] % 8 == 6:
                return "rest"
            assert blank[x] == 1
            return "shared"
        if h < 24:
            blank = step(phase, blank)
            loaded = step(phase, loaded)
    return "apart"


def audit():
    stripes()
    results = []
    for t, layer in enumerate(BOUND["ancestors"]()):
        counts = Counter(compare(t, d, a) for d in layer
                         for a in combinations_with_replacement(pool(t, d), 2))
        results.append(tuple(counts[s] for s in ("loss", "apart", "rest", "shared")))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(audit())
