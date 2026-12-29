"""What can a programmable caller clock imitate on the published dose panel?"""

from collections import defaultdict
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

KICKS = Path(__file__).resolve().parents[3] / "particle_identification/joint/coast_masses/kicks"
CALLER = "2035"


def replies(words):
    """Check all caller entries, including the two unscored issues on each turn."""
    s = words[:words.index(5) + 1].count(4) + 1
    assert s in (2, 3, 4)
    turn = bytes([0, 1, 2])
    assert words == turn + bytes([4] * (s - 1) + [5]) + turn + bytes([4, 4, 4, 5])
    return s


def witness(previous, s, sign):
    """Supply the velocity and certify the four-event construction in TIMING.md."""
    # A deliberately programmed rule. No dose label enters it.
    assert previous == bytes([5]) * len(previous)
    index = 3 * len(previous) + 2 - s if previous else 0
    u = F(1, 13) + sign * F(index, 10000)
    # K = D squared. Its inverse map u(K) is increasing and positive for K > 1.
    low, high = F(116, 100), F(118, 100)
    assert u > 0 and (low - 1)**2 / (4 * low) < u**2 < (high - 1)**2 / (4 * high)
    a, e, h = F(5, 1000), F(1, 1000), F(797, 1000)
    # b(K) is decreasing. Every intermediate time fits, with strict room
    # after the second question for two more issues on that same credit.
    for k in (low, high):
        b = (4 + h - k * (s + e - a)) / (2 + k)
        assert 0 < b < h and b + 3 * e < F(4, 5)
        assert (4 + h - 2 * b) / (s + b + e - a) == k
    return u


def check():
    raw = json.loads(gzip.decompress((KICKS / "books.json.gz").read_bytes()))
    assert raw["roster"][CALLER][0] == 2044
    assert sorted(raw["roster"][CALLER])[1:] == [2038, 2044]
    groups = defaultdict(list)
    zero = set()
    for name, row in raw["cases"].items():
        mode, k, shift = name.split("/")
        prior = bytes.fromhex(row["prepare"].get(CALLER, ""))
        inquiry = bytes.fromhex(row["inquiry"][CALLER])
        assert [int(CALLER), len(prior), [6]] in row["grants"]
        s = replies(inquiry)
        if mode == "store":
            assert not prior and s == 2
            continue
        groups[inquiry].append((int(k), len(prior)))
        if k == "0":
            assert not prior
            zero.add((int(shift), s))
        for sign in (-1, 0, 1):
            assert witness(prior, s, sign) == F(1, 13) + sign * F(int(k), 10000)
    assert len(raw["cases"]) == 18 and zero == {(0, 2), (1, 4), (2, 3)}
    assert sorted(pair for word, group in groups.items() if replies(word) == 4
                  for pair in group) == [(0, 0), (1, 1), (4, 2), (7, 3)]
    assert max(map(len, groups.values())) == 4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
    print("Caller prefixes, four memory classes and three programmed slopes verified.")
