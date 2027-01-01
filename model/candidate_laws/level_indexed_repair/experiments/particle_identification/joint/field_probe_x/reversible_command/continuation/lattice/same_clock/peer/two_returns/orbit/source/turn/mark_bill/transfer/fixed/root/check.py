"""Check the six measured pairs and the restrictions on a half pulse."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))


def table(wheel):
    """Decode a from just the last three B,C pairs on the steady response."""
    result = {}
    for a in range(8):
        strip = tuple(
            (int(wheel[i % 8][0]), int(not wheel[(i - 2) % 8][1]))
            for i in (a - 4, a - 2, a)
        )
        assert strip not in result
        result[strip] = a
    return result


def pair(wheel, a, k):
    """Return None if the reading is outside the twelve occupied labels."""
    (r,) = (j for j in range(4) if not wheel[(a + 2 * j) % 8][0])
    if k not in (1, 2, 3) or (r and k != 4 - r):
        return None
    return a % 2, r or k


def residues(wheel):
    """Enumerate every split modulo eight that stays in the measured pair."""
    labels = {}
    for a, k in product(range(8), range(1, 4)):
        group = pair(wheel, a, k)
        if group is not None:
            key = (group, int(wheel[a][0]))
            assert key not in labels
            labels[key] = a, k
    assert len(labels) == 12
    for (group, bit), (a, k) in labels.items():
        possibilities = set()
        for f, y in product(range(3), range(8)):
            target = (a + f + 3 * y) % 8
            if pair(wheel, target, 3 - f) == group:
                flipped = int(wheel[target][0]) != bit
                possibilities.add((flipped, (f + y) % 8))
        assert possibilities == {(True, 2), (False, (2 + 2 * k) % 8)}
    return labels


def check(lab):
    p, h, d, _, _, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    assert sorted(chart[f][1]) == sorted([p, d, y])
    assert chart[y][1].count(f) == 1 and chart[y][1].count(-1) == 2
    wheel = R["W"]["wheel"](chart, p, f, y, 2)
    steady, step = R["W"]["cycle"](chart, p, f, y, 2)
    decode = table(wheel)
    labels = residues(wheel)
    census = Counter()
    results = Counter()
    unmatched = Counter()
    for g, j in R["INPUTS"]:
        for mode in R["MODES"]:
            run = lab["runs"][f"{g}{j}{mode}"]
            b, c, memory, _ = R["read"](lab, run)
            grants = run["grants"]
            # Check the decoder's domain separately with the branch replay.
            state = (0, 0, 0, 0)
            cuts = {}
            for t in range(1, 65):
                state, output = step(state)
                assert output[0] == b[t]
                if t in (48, 56, 64):
                    a = decode[tuple((b[q], c[q]) for q in range(t - 2, t + 1))]
                    assert state == steady[(a + 2) % 8] and state[0] == 0
                    original = R["phase"](wheel, b, c, t)
                    if original is None:
                        unmatched[mode, t] += 1
                    else:
                        assert original == a
                    cuts[t] = a, memory[t], pair(wheel, a, memory[t])
                df, dy = grants.get(str(t), (0, 0))
                state = (state[0] + df, state[1] + dy, *state[2:])
            a, k, group = cuts[48]
            assert labels[group, b[48]] == (a, k)
            census[mode, group, b[48]] += 1
            for t in (48, 56):
                df, dy = grants.get(str(t), (0, 0))
                target, code, _ = cuts[t + 8]
                assert code == 3 - df
                assert target == (cuts[t][0] + df + 3 * dy) % 8
            same = cuts[56][2] == group
            changed = b[56] != b[48]
            results[mode, same, changed] += 1
            assert same == (
                mode == "flip"
                or (mode == "idle" and k == 3)
                or (mode == "together" and k == 1)
            )
            if mode == "flip":
                assert changed and cuts[64] == cuts[48]
    for mode in R["MODES"]:
        for group, bit in labels:
            assert census[mode, group, bit] == (3 if bit else 1)
    assert unmatched == {("together", 56): 3}
    assert results == {
        ("idle", True, False): 8,
        ("idle", False, False): 16,
        ("together", True, False): 8,
        ("together", False, False): 16,
        ("odd", False, True): 12,
        ("odd", False, False): 12,
        ("flip", True, True): 24,
    }
    print(p, h, "results (action, same pair, changed B)", dict(results))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    labs = R["archive"]()
    assert len(labs) == 2
    for placement in labs:
        check(placement)
