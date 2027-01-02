"""Enumerate the remaining necessary cases for a four-state violation of 4/11."""

from itertools import combinations, product


def dc(w):
    return next(i for i in range(1, len(w) + 1) if w[i:] in w[:-1])


def shortest():
    for n in range(5, 18):
        for rest in product("01", repeat=n - 1):
            w = "0" + "".join(rest)
            if dc(w) > 4 and dc(w[:-1]) <= 4 and dc(w[1:]) <= 4:
                assert dc(w) == 5
                yield w


def conflict(w, i, j):
    # None denotes prefix compatibility.
    return next((r for r, (x, y) in enumerate(zip(w[i:], w[j:])) if x != y), None)


def assignments(w, owners=()):
    j = len(owners)
    if j == len(w):
        yield owners
        return
    # Number states in order of first occurrence as suffix maximizers.
    for z in range(min(4, 2 + max(owners, default=-1))):
        for i, u in enumerate(owners):
            r = conflict(w, i, j)
            if u == z and r is not None and r < j - i:
                break
        else:
            yield from assignments(w, (*owners, z))


def allows(w, i, j, s):
    # Can a witness for i,j also own suffix s?
    r = conflict(w, j, s)
    if r is None:
        return True
    if conflict(w, 2 * j - i, s) is not None:
        return False
    return not ((s > j and r < s - j) or (s < i and r < i - s))


def witnesses(w, owners, i, j):
    for z in range(4):
        if z == owners[i] or owners[:5].count(z) >= 2:
            continue
        if all(allows(w, i, j, s) for s, v in enumerate(owners) if v == z):
            yield z


def remains(w, owners):
    pairs = [(i, j) for i, j in combinations(range(5), 2) if owners[i] == owners[j]]
    assert pairs
    if max(owners[:5].count(z) for z in range(4)) >= 3:
        return False
    # At the first conflict, the later shifted index must reach at
    # least the last index in a collision pair.
    end = max(j for _, j in pairs)
    if any(j + conflict(w, i, j) < end for i, j in pairs):
        return False
    for choice in product(*(witnesses(w, owners, i, j) for i, j in pairs)):
        if len(pairs) == 2:
            (a, b), (i, j) = pairs
            if choice[0] == choice[1] and all(
                conflict(w, r, s) is not None
                for r in (b, 2 * b - a)
                for s in (j, 2 * j - i)
            ):
                continue
        else:
            # A single collision means each state owns a first-five suffix.
            ((i, j),) = pairs
            s = owners.index(choice[0])
            assert s < 5
            ell = j + s - i
            if i < s < j and w[s] != w[j] and ell < 5:
                r = conflict(w, s, ell)
                if r is not None and r < ell - s:
                    continue
            if j == i + 1 and j + 2 < 5 and s == j + 1 and w[s] != w[s + 1]:
                continue
        return True
    return False


def main():
    words = list(shortest())
    assert len(words) == 16
    survivors = {}
    for w in words:
        if w == "00001":
            print(w, "one-tick theorem")
            continue
        found = ["".join(map(str, h)) for h in assignments(w) if remains(w, h)]
        if found:
            survivors[w] = found
        print(w, *found)
    assert survivors == {
        "001110": ["012230", "012231"],
        "010100": ["010120", "010122"],
        "0101110": ["0102210"],
        "0110111": ["0110221", "0110222", "0120311", "0120313", "0120331", "0120333"],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
