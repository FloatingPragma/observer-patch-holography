"""Check both branch reports, then give the detector only P's intake sizes."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
SOURCE = run_path(str(HERE / "read.py"))
VERIFY = run_path(str(HERE / "verify.py"))


def area(word):
    """Eight actual transitions, including the next measured intake."""
    assert len(word) == 9 and word[0] == word[-1]
    edges = Counter(pairwise(word))
    return edges[1, 3] - edges[3, 1]


def forward(word):
    """One side of the reflection plane. Only changes of size are visible."""
    changes = [word[0]]
    for k in word[1:]:
        if k != changes[-1]:
            changes.append(k)
            if len(changes) == 5:
                break
    assert len(changes) == 5
    if changes[0] != 1 or 1 in changes[1:]:
        return 0
    return 1 if changes[1] == 3 else -1


def held(word, gaps, lag):
    """Exact area from interval overlaps, with a ninth interval for the guard."""
    assert len(word) == len(gaps) == 9 and 0 < lag <= min(gaps)
    times = list(accumulate(gaps, initial=0))
    out = Counter()
    for i, a in enumerate(word[:-1]):
        for j, b in enumerate(word):
            lo = max(times[i], times[j] - lag)
            hi = min(times[i + 1], times[j + 1] - lag)
            out[a, b] += max(0, hi - lo)
    length = times[8]
    assert sum(out.values()) == length
    assert out[1, 3] - out[3, 1] == lag * area(word)
    return Fraction(out[1, 3] - out[3, 1], length)


def roll(word, k):
    k %= len(word)
    return word[k:] + word[:k]


def reversible(word):
    return any(roll(word, k) == word[::-1] for k in range(len(word)))


def intake(s, f):
    return tuple(1 + a + b for a, b in zip(s, f, strict=True))


def direction(b):
    return int(b == 1) - int(b == 3)


def predict(calibration, inc, s, f, setting):
    """Only groups 13–20 and the intervention. Group 43 is 30 positions later."""
    slow, fast = [
        tuple(int(3 + inc.index(u) in g) for g in calibration) for u in (s, f)
    ]
    b = SOURCE["B"]["coincidence"](slow, fast)
    if setting.startswith("slow"):
        k = int(setting[-1])
        a, d = k + 3 * (3 - k), 4
    else:
        nf, ny, _ = SOURCE["M"]["SETTINGS"][setting]
        a, d = 0, (nf + 3 * ny) // 2
    before = roll(intake(slow, fast), 30)
    after = intake(roll(slow, 30 + a), roll(fast, 30 + d))
    return b, (b + a - d) % 4, before, after


def check():
    stats, paths, shifted = Counter(), Counter(), Counter()
    for name in ("books", "slow"):
        labs = SOURCE["archive"](HERE / (name + ".json.gz"), SOURCE["DIGESTS"][name])
        for lab in labs:
            p, h, _, s, _, f, _ = lab["sites"]
            chart = {int(k): v for k, v in lab["chart"].items()}
            inc = chart[p][1]
            for key, run in lab["runs"].items():
                stats["payments"] += VERIFY["replay"](lab, chart, key)
                groups = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))
                assert all(
                    3 + inc.index(h) in g
                    and len(set(g)) == len(g)
                    and set(g) <= {3, 4, 5}
                    for g in groups[1:65]
                )
                old, b, before, after = predict(groups[13:21], inc, s, f, key[2:])
                sign = direction(b)
                stats["ignored"] += before != after
                stats["ignored sign"] += direction(old) != sign
                stats[name, sign] += 1
                # No names in the blind measurement. Labels return for the audit.
                sizes = tuple(map(len, groups))
                assert sizes[43:60] == after * 2 + after[:1]
                for j in (43, 51):
                    section = sizes[j : j + 9]
                    assert area(section) == sign
                    assert area(section[::-1]) == -sign
                    pairs = Counter(pairwise(section))
                    tv = sum(
                        abs(pairs[a, b] - pairs[b, a])
                        for a, b in product((1, 2, 3), repeat=2)
                    )
                    assert tv == 6 * abs(sign)
                    u, v = [
                        tuple(int(3 + inc.index(r) in g) for g in groups[j : j + 9])
                        for r in (s, f)
                    ]
                    assert (u[0], v[0]) == (u[-1], v[-1])
                    assert not any(a and c for a, c in pairwise(u))
                    assert all(a or c for a, c in pairwise(v))
                    assert reversible(u[:-1]) and reversible(v[:-1])
                    assert reversible(tuple(zip(u[:-1], v[:-1], strict=True))) == (
                        sign == 0
                    )
                    assert reversible(section[:-1]) == (sign == 0)
                    assert SOURCE["B"]["coincidence"](u[:-1], v[:-1]) == b
                    assert (
                        sum(u[i] * v[i + 1] - v[i] * u[i + 1] for i in range(8)) == sign
                    )
                    stats["pairs"] += 8
                # Retrospective extension to all eight origins, actual ends only.
                for j in range(40, 48):
                    path = sizes[j : j + 17]
                    paths[path] += 1
                    shifted[sizes[j + 1 : j + 18]] += 1
                    left, right = path[8::-1], path[8:]
                    assert area(right) == -area(left) == sign
                    a, c = forward(left), forward(right)
                    assert c == (sign if path[8] == 1 else 0) and a == -c
                    stats["reflection"] += area(left) * area(right)
                    stats["changes"] += a * c
    assert paths == shifted == Counter({t[::-1]: n for t, n in paths.items()})
    assert len(paths) == 32 and paths.total() == 2304
    assert [stats["books", i] for i in (-1, 0, 1)] == [64, 128, 64]
    assert [stats["slow", i] for i in (-1, 0, 1)] == [4, 24, 4]
    assert (stats["ignored"], stats["ignored sign"]) == (160, 144)
    assert stats["payments"] == 5615711 and stats["pairs"] == 4608
    assert stats["reflection"] == -1088 and stats["changes"] == -136
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
