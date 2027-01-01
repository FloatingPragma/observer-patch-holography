"""Fit one outside journal to pulse orders, then test what it predicts for 170."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ISSUE = run_path(str(HERE / "issue.py"))
D = ISSUE["D"]
W = ISSUE["W"]
SPANS = run_path(str(HERE.parents[1] / "relay/contact/paths.py"))["spans"]
DIGEST = "fb685eddded7bff151e7f3c5cc83fa412c1a8626a0e49cfe5ca9c5371f7dea37"


def inputs(group):
    if group in D["DIGESTS"]:
        return D["panels"](group)
    if group == "five":
        return D["REPLAY"]["D"]["trials"](5)
    return D["REPLAY"]["events"](int(group))


def lengths(w, r):
    a, b, _ = D["trace"](w, r["sink"], (135,))
    return [[s[0] for s in z] for z in (a, b)]


def book(group, key):
    return next((w, r) for k, w, r, *_ in inputs(group) if k == key)


def single():
    """The common rate is above 9/8. Which individual reader could suffice?"""
    w, r = book("paired", "A/paired7-44-71")
    a, b, low, high = D["projection"](w, r)
    assert (low[16], high[19]) == (21, 24)
    assert not D["differences"](w, 17, 21)
    assert D["differences"](w, 20, 24) == {71, 100, 135}
    for key, u in (("A/paired6-29-31", 100), ("B/paired6-46-71", 71)):
        w, r = book("paired", key)
        _, _, low, high = D["projection"](w, r)
        assert (low[16], high[24]) == (21, 30)
        for i, j in ((17, 21), (25, 30)):
            assert u not in D["differences"](w, i, j)


def constraints(row, prefix):
    a, b = prefix
    low, high = row[2:4]
    assert len(row[0]) == len(low) == len(high) == len(a)
    assert len(row[1]) == len(b)
    assert all(z == sorted(z) for z in prefix)
    lower = {(i, j, a[i] - b[j - 1]) for i, j in enumerate(low) if j}
    upper = {(i, j, b[j - 1] - a[i]) for i, j in enumerate(high) if j}
    assert all(n >= 0 for _, _, n in lower)
    assert all(n > 0 for _, _, n in upper)
    return lower, upper


def required(lower, upper):
    # Subtract a lower offset constraint from an upper one.
    return max(
        Fraction(23 * (k - i) + 20 * (j - s), m + n)
        for i, j, m in lower
        for k, s, n in upper
    )


def dates(prefix, c, origin):
    a, b = prefix
    return (
        [origin + 23 * i + c * n for i, n in enumerate(a)],
        [20 * j + c * n for j, n in enumerate(b, 1)],
    )


def one_clock(w, b):
    """Only observer 170 needs to compare these three durations."""
    pulses = [i for i, entry in enumerate(w[170]) if entry == (1, 135)]

    def counts(lo, hi):
        events = Counter(w[170][pulses[lo - 1] + 1 : pulses[hi - 1] + 1])
        assert sorted(events) == [(i, u) for i in (0, 1) for u in (131, 135, 215)]
        return tuple(events[key] for key in sorted(events))

    assert counts(13, 21) == (6, 7, 7, 8, 8, 4)
    assert counts(21, 33) == (12, 11, 11, 12, 12, 9)
    assert SPANS(w, 170, 135, (13, 21, 33))[:2] == (40, 78)
    assert counts(13, 17)[3:5] == counts(17, 21)[3:5] == (4, 4)
    assert (b[16] - b[12], b[20] - b[16]) == (26, 22)


def later(w, r, row, pair, prefix):
    """The same dates admit shorter, equal and longer second flights."""
    ISSUE["dispatch_bounds"](w, r["sink"])
    x, y = dates(prefix, 10, Fraction(117, 2))
    for i, j in enumerate(row[2]):
        if j:
            assert y[j - 1] < x[i]
    for i, j in enumerate(row[3]):
        if j:
            assert x[i] < y[j - 1]
    for i, j, values in ((17, 21, (2,)), (28, 32, (1, 2, 3))):
        for v in values:
            issue = 4 * x[i - 1] - v
            assert 4 * max(x[i - 2], y[j - 1]) < issue < 4 * min(x[i - 1], y[j])
    if 46 not in pair:
        a, b = prefix
        one_clock(w, b)
        assert [a[i - 1] for i in (10, 17, 28)] == [71, 124, 192]
        assert [b[j - 1] for j in (13, 21, 33)] == [76, 124, 196]
        assert (y[20] - y[12], y[32] - y[20]) == (640, 960)
        _, old = W["dates"](row, 30)
        assert (old[20] - old[12], old[32] - old[20]) == (6758, 8754)
        assert x[16] - y[20] == Fraction(13, 2) and x[27] - y[32] == Fraction(-41, 2)


def check(rebuild):
    raw = decompress((HERE / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    rows = D["archive"]("compared", ISSUE["EARLIER"])
    assert set(data) == set(rows) | {"within"}
    rows["within"] = {}
    pairs = set()
    for key, w, r, marks in inputs("within"):
        row = D["projection"](w, r, marks)
        pair = tuple(map(int, key.split("-")[1:]))
        pairs.add(pair)
        rows["within"][key] = row
        fresh = lengths(w, r)
        assert fresh == data["within"][key]
        later(w, r, row, pair, fresh)
    assert pairs == W["PAIRS"]
    single()
    all_low, all_high = set(), set()
    local = set()
    settings = set()
    for group, cases in data.items():
        assert cases.keys() == rows[group].keys()
        if rebuild and group != "within":
            assert {k: lengths(w, r) for k, w, r, *_ in inputs(group)} == cases
        for key, prefix in cases.items():
            low, high = constraints(rows[group][key], prefix)
            all_low.update(low)
            all_high.update(high)
            local.update(
                (23 * (k - i) + 20 * (j - s), m + n)
                for i, j, m in low
                for k, s, n in high
            )
            settings.add(
                D["setting"]("paired", key.replace("fresh", "paired"))
                if group == "within"
                else D["setting"](group, key)
            )
    assert len(settings) == 3275
    fresh = max(Fraction(a, b) for a, b in local)
    common = required(all_low, all_high)
    print(
        len(settings),
        "settings, infimum with fresh origins",
        fresh,
        "and common",
        common,
    )
    print("Minimum gain on every upper comparison", min(n for i, j, n in all_high))
    assert fresh == 8 and common == Fraction(29, 3)
    assert max(j * 20 - i * 23 - 10 * n for i, j, n in all_low) == 58
    assert min(j * 20 - i * 23 + 10 * n for i, j, n in all_high) == 59
    assert (9, 13, 0) in constraints(rows["0"]["A/10"], data["0"]["A/10"])[0]
    assert (37, 44, 3) in constraints(rows["0"]["A/10"], data["0"]["A/10"])[1]
    assert (14, 19, 0) in constraints(
        rows["final"]["A/long8-0"], data["final"]["A/long8-0"]
    )[0]
    print("18 flight controls, 12 predictions for an independent timer.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--rebuild"]):
        raise SystemExit("Enable assertions. Use --rebuild to replay all signed books.")
    check(bool(sys.argv[1:]))
