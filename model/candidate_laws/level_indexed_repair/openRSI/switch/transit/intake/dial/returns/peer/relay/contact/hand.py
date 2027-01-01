"""Two occurrences of each known payee separate under equal elapsed times."""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "waiting.py"))
Z = W["Z"]
# First start, first end, second start, second end, common hand and later hands.
TESTS = (
    (27, 30, 33, 35, 215, 135, 131),
    (18, 33, 21, 36, 135, 215, 135),
    (20, 36, 23, 38, 131, 135, 131),
)


def hands(w, r):
    # At a close predict the next payee from the last paid issue. Verify
    # every issue against its receiver, including the first calibration.
    doors, _ = r["roster"]["170"]
    assert doors == [131, 215, 135]
    received = {v: [j for j, t in enumerate(w[v]) if t == (1, 170)] for v in doors}
    sent = Counter()
    n = r["start"]["170"][0]
    assert n == 16
    prev = None
    paid = {}
    for j, (inc, v) in enumerate(w[170]):
        if inc:
            n += 1
            continue
        assert sent[v] < len(received[v])
        sent[v] += 1
        if prev is not None:
            assert v == doors[(doors.index(prev) + 1) % 3]
            if w[170][j - 1][0]:
                paid[n] = v
        prev = v
    assert all(sent[v] == len(received[v]) for v in doors)
    return paid


def differences(basis):
    @cache
    def date(i):
        return W["reduce"]({(170, i): 1}, basis)

    def gap(i, j):
        return W["plus"](date(j), date(i), -1)

    return gap


def gaps(w, r):
    es = W["arrows"](w, r, W["READERS"])
    keep = [e for e in es if len(e[-1]) <= 1]
    gap = differences(W["build"](keep))
    feasible = Z["existence"](w, r, [(a, b) for a, b, _, _ in es], "168", W["READERS"])
    assert all(isinstance(t, int) for t in feasible.values())

    # Removing the one-later-payer comparisons frees the first test.
    last = W["build"]([e for e in es if not e[-1]])

    def final(i, j):
        return W["reduce"](W["equation"]((170, i), (170, j)), last)

    assert final(27, 30) != final(33, 35)
    return gap, es


def ladder(paid, gap, limit):
    unit = gap(20, 21)
    assert unit
    targets = {
        tuple(sorted((i, n * v) for i, v in unit.items())): n
        for n in range(1, limit + 1)
    }
    witness = {}
    for i, j in combinations(sorted(paid), 2):
        if paid[i] != paid[j]:
            n = targets.get(tuple(sorted(gap(i, j).items())))
            if n is not None:
                witness.setdefault(n, (i, j))
    assert set(witness) == set(range(1, limit + 1))
    print("Multiples 1 to", limit, *[witness[n] for n in range(1, limit + 1)])


def main():
    for size in (10, 11):
        found = set()
        for key, w, r, _ in Z["trials"](size):
            if key[1:] != ("168", "27-50-71"):
                continue
            arm = key[0]
            found.add(arm)
            paid = hands(w, r)
            gap, es = gaps(w, r)
            for i, j, k, later, a, b, c in TESTS:
                assert paid[i] == paid[k] == a and paid[j] == b != c == paid[later]
                assert gap(i, j) == gap(k, later)
            print(size, arm, "three equal-gap comparisons", flush=True)
            if size == 10:
                ladder(paid, gap, 30)
            elif arm != "B":
                ladder(paid, gap, 22)
            else:
                # Extra assumption for the spectral test on this case alone.
                ladder(paid, differences(W["build"](es)), 18)
        assert found == set("ABC")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
