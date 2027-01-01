"""Compare the two closed returns through 18 with variable service throughout."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("read.py")))


def contacts(row, second):
    book = R["tail"](row, 18)
    assert [R["tick"](e) for e in book] == [104, 104, 105, 105, 106, 106, 107, 107]
    assert [e["kind"] for e in book] == ["credit", "debit"] * 4
    for h, ordinal, incoming, reply, stamp in (
        (7, 54, 4 if second else 0, 5, 141),
        (9, 26, 0 if second else 2, 3, 76),
    ):
        i, j = R["ticket"](row, h, ordinal)
        assert i == stamp and j == R["tick"](book[incoming])
        bounce = book[reply]
        (target,) = [e for e in R["tail"](row, h) if e["contact"] == bounce["contact"]]
        assert target["kind"] == "credit" and R["tick"](target) == stamp + 1
    assert R["ticket"](row, 9, 27) == (79, 107)
    # Only 52 and 18 need different turn prices in the construction.
    # They can distinguish the preparations before those turns.
    assert R["tail"](row, 52)[0].get("grantsSincePrevious") == ([1] if second else None)


def witness(paths, second, gaps):
    # Unit flight on every leg, variable positive waits. Set the three
    # required gaps at 18 while matching the two round trips at 7 and 9.
    _, path, ref = paths
    a, b, c, p, q, r = gaps
    assert min(a, b - p, c, p, q, r - a - b) >= 300
    assert ref[:4] == [20, 9, 18, 35]
    visits = [i for i, v in enumerate(path) if v == 18]
    assert visits == ([45, 51, 81] if second else [7, 51, 81])
    assert [path[i + 1] for i in visits] == [35, 9, 7]
    w = [1] * len(path)
    w[0] = 0
    w[51] = 1 if second else p + 1
    w[81] = a + b + 1 if second else 1
    start = 400 if second else 400 + p + q
    targets = (start, p, q) if second else (start, a, b)
    for i, j, gap in zip([0] + visits[:2], visits, targets, strict=True):
        k = path.index(52, i + 1, j)
        w[k] += gap - (j - i) - sum(w[i:j])
        assert w[k] > 0
    # Dates are a witness only. The observer comparisons use differences.
    dates = {u: [] for u in (7, 9, 16, 18)}

    def traverse(route, t, wait):
        for i, u in enumerate(route):
            if i and u in dates:
                dates[u].append(t)
            if i + 1 < len(route):
                t += wait[i]
                if u in dates:
                    dates[u].append(t)
                t += 1
        return t

    end = traverse(path, 0, w)
    launch = dates[18][4] + (r if second else c) - 3
    assert launch > end
    traverse(ref, launch, [0] + [1] * (len(ref) - 1))
    t = dates[18]
    assert [t[i + 2] - t[i] for i in (0, 2, 4)] == list(
        gaps[3:] if second else gaps[:3]
    )
    for book in dates.values():
        assert all(x < y for x, y in zip(book, book[1:]))
    # Each endpoint pair has total delivery time two.
    seven, nine = dates[7], dates[9]
    assert seven[3] - seven[2] == 2 + t[5] - t[4 if second else 0]
    assert nine[2] - nine[1] == 2 + t[3] - t[0 if second else 2]
    assert t[6] - t[0 if second else 2] == nine[7] - nine[1]
    return {u: [d - book[0] for d in book] for u, book in dates.items()}


def compare(paths, gaps, extended):
    a, b, c, p, q, r = gaps
    left, right = [witness(path, second, gaps) for second, path in enumerate(paths)]
    assert left[7] == right[7] and left[16] == right[16]
    assert left[9][:6] == right[9][:6]
    assert (left[9] == right[9]) == extended == (b + c == p + q + r)
    out_a, out_b = [book[18][5] - book[18][3] for book in (left, right)]
    assert 0 < out_a < out_b < q + r
    assert out_b - out_a == a + p + q
    assert b > p and r > a + b
    assert r * b > p * (a + b)
    if extended:
        assert c > a + p + q
    spread = max(Fraction(max(x), min(x)) for x in (gaps[:3], gaps[3:]))
    assert spread * (spread - 1) > (4 if extended else 1)
    return spread


def verify(data, routes):
    n = 10**9
    for label, panel in data.items():
        keys = ("21-33-1", "21-52-1")
        left, right = [panel[k] for k in keys]
        for h in (7, 9, 16):
            assert R["journal"](left, h) == R["journal"](right, h)
        contacts(left, False)
        contacts(right, True)
        paths = [routes[label][k] for k in keys]
        # Approach each sharp infimum with integer dates.
        a = 618033989
        b = n + 300
        m = compare(paths, (a, b, n, n, n, a + b + 300), False)
        t = 1280776406
        z = compare(paths, (t, t, t + 2 * n + 300, n, n, 2 * t + 300), True)
        assert 10**6 * m < 1618035 and 10**6 * z < 2561554
        print(label, "maximum within-book ratios", float(m), float(z))


def check():
    R["main"](verify)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
