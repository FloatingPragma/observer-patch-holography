"""Only the contact directions and, optionally, one bit from a paid original."""

from collections import Counter
from itertools import combinations

MENU = {"two": (2, 4, 6), "three": (3, 6, 9), "four": (4, 8, 12),
        "irregular": (1, 5, 10)}
CASES = tuple((name, d) for name in MENU for d in range(3))


def arrivals(turns):
    return "A" + "".join("BA" if j in turns else "B" for j in range(1, 14))


def destination(d, n):
    return "AWB"[(d+n-1) % 3]


def prompt(turns, d, observer):
    return "".join(">"*(u == observer) + "<"*(destination(d, n) == observer)
                   for n, u in enumerate(arrivals(turns), 1))


def forecast(letters):
    matches = {(name, d) for name, d in CASES
               if prompt(MENU[name], d, "B").startswith(letters)}
    if len(matches) != 1:
        return None
    return next(iter(matches))


def bins(case, who, slack):
    """Own issues to T visible before each T reply. Inclusive endpoints."""
    name, d = case
    line = arrivals(MENU[name])
    return [(line[:n].count(who), line[:n+slack].count(who))
            for n in range(1, 18) if destination(d, n) == who]


def signature(letters):
    return [letters[:j].count(">") for j, c in enumerate(letters) if c == "<"]


def date(case, tag):
    return tag+1+sum(j < tag for j in MENU[case[0]])


def compatible(case, readings, slack, page=None):
    if page is not None and date(case, 3) != page:
        return False
    for listener, word in readings.items():
        if word.count(">") != (4 if listener == "A" else 13):
            return False
        limits, reports = bins(case, listener, slack), signature(word)
        if len(limits) != len(reports):
            return False
        if any(not low <= v <= high for v, (low, high) in zip(reports, limits, strict=True)):
            return False
    return True


def overlap(c, other, readers, slack):
    for who in readers:
        a, b = bins(c, who, slack), bins(other, who, slack)
        if len(a) != len(b):
            return False
        if any(j < p or q < i for (i, j), (p, q) in zip(a, b, strict=True)):
            return False
    return True


def check():
    words = {k: prompt(MENU[k[0]], k[1], "B") for k in CASES}
    assert len({w[:11] for w in words.values()}) < 12
    assert all(forecast(w[:12]) == k for k, w in words.items())
    ahead = 0
    for name, d in CASES:
        count = 0
        for n, sender in enumerate(arrivals(MENU[name]), 1):
            count += (sender == "B") + (destination(d, n) == "B")
            if count >= 12:
                ahead += arrivals(MENU[name]).rindex("A")+1 > n
                break
    assert ahead == 9
    for letters, target in (("B", 26), ("AB", 3)):
        ties = [(a, b) for a, b in combinations(CASES, 2) if overlap(a, b, letters, 1)]
        assert len(ties) == target
        assert [j for j in range(1, 14)
                if all(date(a, j) != date(b, j) for a, b in ties)] == (
                    [3, 6] if letters == "AB" else [])
    menu = [(t, d) for t in combinations(range(1, 13), 3) for d in range(3)]
    classes = [Counter(tuple(prompt(t, d, u) for u in group) for t, d in menu)
               for group in ("B", "AB")]
    assert [(len(c), max(c.values()), sum(n == 1 for n in c.values()))
            for c in classes] == [(90, 24, 8), (297, 8, 126)]
    return ahead, [len(c) for c in classes]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
