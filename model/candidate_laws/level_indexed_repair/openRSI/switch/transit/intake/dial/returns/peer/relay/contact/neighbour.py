"""Compare booked pulse dates against regular receipts and direct replies at 215."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "challenge.py"))
D = run_path(str(HERE.parents[3] / "radar" / "dispatch.py"))
SIX = ("B2", "A1", "B3", "A2", "B8", "A6")


def selected(w):
    """Number the three trains from the purchase. A reply is the very next entry."""
    out = {}
    for u, v, name in ((131, 170, "A"), (170, 135, "B"), (215, 170, "C")):
        k = 0
        for i, (inc, y) in enumerate(w[u]):
            if y == v and (inc or (u == 215 and i and w[u][i - 1] == (1, v))):
                k += 1
                out[u, i] = f"{name}{k}"
    assert [j + 1 for u, j in out if u == 215][:9] == [1, 5, 6, 9, 11, 12, 13, 19, 21]
    assert Counter(x[0] for x in out.values()) == {"A": 17, "B": 20, "C": 20}
    return out


def order(w, sink):
    """Carry the set of selected predecessors along every signed dependency."""
    labels = selected(w)
    mail = defaultdict(deque)
    ready = deque(w)
    pos = Counter()
    past = {u: frozenset() for u in w}
    before = {}
    while ready:
        u = ready.popleft()
        while pos[u] < len(w[u]):
            i = pos[u]
            inc, v = w[u][i]
            if inc:
                if not mail[v, u]:
                    break
                past[u] |= mail[v, u].popleft()
            name = labels.get((u, i))
            if name:
                before[name] = past[u]
                past[u] |= {name}
            if not inc and v != sink:
                if not mail[u, v]:
                    ready.append(v)
                mail[u, v].append(past[u])
            pos[u] += 1
    assert all(pos[u] == len(w[u]) for u in w) and not any(mail.values())
    return before


def brackets(before, k):
    earlier = [i for i in range(1, 21) if f"C{i}" in before[k]]
    later = [i for i in range(1, 21) if k in before[f"C{i}"]]
    return max(earlier, default=0), min(later, default=21)


def calendar(w, r, step):
    assert D["READERS"] == (77, 106, 50, 71)
    a, b, _ = D["trace"](w, r["sink"])

    def f(x):
        return 12 * sum(x[:2]) + 30 * sum(x[2:])

    return {f"A{i + 1}": 105 + step * i + f(x) for i, x in enumerate(a)} | {
        f"B{j}": 40 * j + f(x) for j, x in enumerate(b, 1)
    }


def respects(before, dates):
    return all(dates[p] < t for k, t in dates.items() for p in before[k] if p in dates)


def spread(before, dates):
    """Sharp lower bound on the longest C gap and upper bound on the shortest."""
    assert respects(before, dates)
    lower, upper = {}, {}
    for i in range(1, 21):
        c = f"C{i}"
        lower[i] = max((t for x, t in dates.items() if x in before[c]), default=None)
        upper[i] = min((t for x, t in dates.items() if c in before[x]), default=None)
    long, short = F(0), None
    for i in range(1, 20):
        for j in range(i + 1, 21):
            if upper[i] is not None and lower[j] is not None:
                long = max(long, F(lower[j] - upper[i], j - i))
            if lower[i] is not None and upper[j] is not None:
                bound = F(upper[j] - lower[i], j - i)
                short = bound if short is None else min(short, bound)
    return long, short


def check(size, tag, w, r):
    assert Z["P"]["read"](w, r) == ((20, 29), (23, 31), (35, 46))
    before = order(w, r["sink"])
    assert tuple(brackets(before, k) for k in SIX) == (
        (1, 2),
        (1, 4),
        (3, 4),
        (3, 5),
        (7, 9),
        (7, 10),
    )
    assert all(p in before[q] for p, q in zip(SIX, SIX[1:]))
    assert "B5" in before["C5"] and "C6" in before["A4"]
    assert "A4" in before["B8"]
    if size == 10:
        assert "A4" in before["B12"] and "B12" in before["C12"]
    long = F(925) if size == 11 else F(1967 if tag == "B" else 1877, 2)
    short = 163 if tag == "B" else 433
    for step in (46, 48):
        dates = calendar(w, r, step)
        six = {k: dates[k] for k in SIX}
        assert tuple(six.values()) == (
            1904,
            1929,
            2712,
            2697 + step,
            6980,
            6765 + 5 * step,
        )
        assert spread(before, six) == (F(2134, 3), 808)
        assert respects(before, six | {f"C{i}": 410 + 750 * i for i in range(1, 21)})
        assert dates["B5"] == 4562
        assert dates["A4"] - dates["B5"] == short + 3 * (step - 46)
        if step == 46:
            if size == 10:
                assert dates["B12"] == 10626
            assert spread(before, dates) == (long, short)
        else:
            assert respects(before, dates)
    print(size, tag, long, short, (long - short) / (long + short))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for size in (10, 11):
        seen = set()
        for (tag, mode, key), w, r, _ in Z["trials"](size):
            if (mode, key) == ("168", "27-50-71"):
                check(size, tag, w, r)
                seen.add(tag)
        assert seen == set("ABC")
