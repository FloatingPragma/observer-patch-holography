"""Predict exact carried marks, check causal priority and reconstruct both dates."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
P = run_path(str(HERE.parent / "past_93.py"))
PANELS = {
    3120: ("both", "e7e49614b4a186aef8ee0ab5fe4acb55aca04849f750527d9b4396cc38a42ce7"),
    1820: ("two", "b8617f214e010c6408bad43095745296ecde7e5b0ac5e56f681ec04205e2a370"),
}
PATTERN = {
    (10, False): "0101",
    (38, True): "1010",
    (10, True): "1100",
    (38, False): "0000",
}


def available(books):
    # Follow entry eight at 23 to each end via first onward payments.
    def arrive(path):
        pos = 7
        for u, v in pairwise(path):
            send = books[u].index(-v, pos)
            nth = books[u][: send + 1].count(-v)
            pos = [j for j, p in enumerate(books[v]) if p == u][nth - 1]
            assert P["link"](books, u, send + 1, v, pos + 1)
        assert pos % 2 == 0
        return pos // 2 + 1

    assert arrive((23, 40)) == 2
    # Either of the two branches suffices for causal precedence.
    assert min(arrive((23, 10, 3, 8, 19)), arrive((23, 38, 21, 8, 19))) < 5


def increases(marks):
    # Exact first receipts only, excluding marks predating the opening.
    assert marks == sorted(marks)
    return {
        x: i for i, x in enumerate(marks, 1) if x > 0 and (i == 1 or marks[i - 2] < x)
    }


def trips(f, side):
    turns = increases(f[1 - side])
    back = increases(f[side])
    own, peer = (1, 3) if side else (3, 1)
    return {
        i: own * (back[j] - i) + peer * (j - f[side][i - 1])
        for i, j in turns.items()
        if j in back
    }


def registered(f, placement):
    a, b = [trips(f, t) for t in (0, 1)]
    expected = {
        (3, 10): (12, Counter({15: 300}), 155),
        (3, 38): (15, Counter({15: 300}), 155),
        (21, 10): (15, Counter({12: 75, 15: 150, 18: 75}), 154),
        (21, 38): (12, Counter({12: 300}), 310),
    }
    first, sample, returns = expected[placement]
    assert (len(a), a[2], b[1]) == (311, first, 12)
    assert Counter(a[i] for i in range(5, 903, 3)) == sample
    assert Counter(v for i, v in b.items() if i != 1) == Counter({12: returns})
    # The later first arrivals at 19 are not sent back as exact marks.
    assert set(b) == {
        j for j, i in increases(f[0]).items() if i == j + 1 and j + 3 <= len(f[1])
    }
    if placement == (3, 10):
        assert increases(f[0])[4] == 5 and increases(f[0])[7] == 9
        assert (a[5], b[4]) == (15, 12)
    if placement in ((3, 10), (21, 38)):
        # Matched launch and arrival spacings determine the gain in each trial.
        assert increases(f[1])[5] == 7 and increases(f[1])[11] == 13
        assert 3 * 6 + f[0][10] - f[0][4] == 6 + 3 * (f[1][12] - f[1][6]) == 24
    print(
        placement,
        "first then all later at 19",
        first,
        Counter(v for i, v in a.items() if i != 2),
        "at 40",
        Counter(b.values()),
    )


def dates(f, word, total, vary=None):
    # Date 40[1], 19[1] at zero on their respective books.
    n = len(f[0])
    s = Fraction(1, 1000)
    b = {1: 0}
    a = {1: 0}
    for t, j in enumerate(range(1, n, 3)):
        late = 0 if t == 0 else int(word[(t - 1) % 4])
        assert int(f[0][j] != j) == late  # 19 knows it at receipt j+1.
        b[j + 1], b[j + 2] = b[j] + 1, b[j] + 2
        if vary is None:
            b[j + 3] = b[j] + total - late
            a[j + 1] = b[j + 3] - total // 2
            a[j + 2], a[j + 3] = a[j + 1] + 1, a[j + 1] + 2
        else:
            assert total == 4 and vary in ("U", "V")
            b[j + 3] = b[j] + 4
            a[j + 1] = b[j] + 2 - (s * late if vary == "U" else 0)
            a[j + 2], a[j + 3] = a[j + 1] + s, a[j + 1] + 1
    # The last blocks extrapolate beyond the cut. Test actual receipts only.
    for row, x, y, delay, direction in (
        (f[0], a, b, total - total // 2, "V"),
        (f[1], b, a, total // 2, "U"),
    ):
        assert all(x[i] < x[i + 1] for i in range(1, n))
        assert all(y[k] < x[i] for i, k in enumerate(row, 1) if k > 0)
        expected = {delay}
        if direction == vary and "1" in word:
            expected.add(delay + s)
        assert {x[i] - y[k] for k, i in increases(row).items()} == expected
    assert b[3] - b[2] == 1
    gaps = [b[j + 3] - b[j] for j in range(4, n - 2, 3)]
    assert max(gaps) == total
    return tuple(i for i, v in enumerate(gaps) if v == total)


def receipt(books, path, pos):
    """First onward payments from a signed entry, counted at the last receiver."""
    for u, v in pairwise(path):
        send = books[u].index(-v, pos)
        nth = books[u][: send + 1].count(-v)
        pos = [j for j, p in enumerate(books[v]) if p == u][nth - 1]
        assert P["link"](books, u, send + 1, v, pos + 1)
    return sum(v > 0 for v in books[path[-1]][: pos + 1])


def warning(ref, changed, rev):
    a, b = ref[2], changed[2]

    def different(left, right):
        return next(i for i, (x, y) in enumerate(zip(left, right)) if x != y)

    for side in (0, 1):
        assert a[0][7 * side].startswith(b[0][7 * side])
    assert [different(x, y) + 1 for x, y in zip(a[1], b[1], strict=True)] == [239, 236]
    assert [trial[1][1][235] - 121 for trial in (a, b)] == [233, 236]
    assert [trial[1][0][238] - 122 for trial in (a, b)] == [238, 235]
    words = [P["decode"](trial[0], rev) for trial in (a, b)]
    pos = different(*(w[23] for w in words))
    assert pos + 1 == 1402 - rev
    # Compare two identifiable paths back to 23 in its own receipt ordinals.
    for w, early, late in zip(
        words, (235, 236), ((714 - rev, 720), (713, 709)), strict=True
    ):
        assert receipt(w, (23, 10, 3, 8, 19), pos) == early
        assert (
            receipt(w, (40, 23), 2 * (236 - 1)),
            receipt(w, (19, 8, 3, 10, 23), 2 * (239 - 1)),
        ) == late


def panel(amount):
    name, digest = PANELS[amount]
    data = F["R"]["read"](HERE / (name + ".json.gz"), digest)
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    for key, *rows in data:
        menu = [[u, amount, v, amount] for u, v in product((3, 21), (10, 38))]
        if amount == 1820:
            menu.append([3, 1820, 10, 780])
        assert [r[0] for r in rows] == menu
        assert len({(r[2][0][-1], tuple(r[2][1][1])) for r in rows[:4]}) == 1
        fingerprints = {}
        for grants, start, (words, raw) in rows:
            assert start == [121, 122]
            u, x, v, y = grants
            assert (
                words
                == F["H"]["regenerate"](
                    False,
                    key[0],
                    1,
                    [x, y, x if u == 21 else 0, y if v == 38 else 0, -1],
                )[1]
            )
            books = P["decode"](words, key[0])
            available(books)
            first, received = books[23][0], books[23][7] > 0
            word = PATTERN[first, received]
            f = [[k - start[1 - t] for k in raw[t]] for t in (0, 1)]
            F["audit"](words, key[0], F["clip"](raw, start))
            at19, at40 = map(increases, f)
            limit = min(map(len, f))
            js = range(4, limit - 1, 3)
            failures = [
                j
                for t, j in enumerate(js)
                if at19.get(j) != j + 1 + int(word[t % 4]) or at40.get(j - 2) != j
            ]
            if x != y:
                warning(rows[0], rows[-1], key[0])
                assert word == fingerprints[3, 10][0] == "0101"
                assert (limit, failures[0], f[1][237], at19[238]) == (
                    330,
                    238,
                    239,
                    244,
                )
                print("unequal, first miss", failures[0])
                continue
            assert len(f[0]) == len(f[1]) == 3 * amount // 10
            assert not failures and at19[1] == 2
            assert set(at19) == {1, *js} and set(at40) == {j - 2 for j in js}
            if amount == 3120:
                registered(f, (u, v))
            signatures = {dates(f, word, d) for d in (Fraction(7, 2), 4, 5, 8)}
            for direction in ("U", "V"):
                dates(f, word, 4, direction)
            assert len(signatures) == 1
            fingerprints[u, v] = word, signatures.pop()
        assert len({s for _, s in fingerprints.values()}) == 4
        print(amount, "reverse priority", key[0], "per balanced run", amount // 10 - 1)

    for t, expected in enumerate((4, 1)):
        readings = [
            [(words[7 * t], tuple(raw[t])) for _, _, (words, raw) in group[1:5]]
            for group in data
        ]
        assert readings[0] == readings[1] and len(set(readings[0])) == expected
    return data


def prefix(long, short):
    # Stop immediately before either donor first spends fewer than three.
    w = run_path(str(HERE / "warning.py"))
    openings = F["R"]["read"](HERE / "warning.json.gz", w["DIGEST"])
    fixed = 0
    for (key, opening, *_), (k1, *larger), (k2, *smaller) in zip(
        openings, long, short, strict=True
    ):
        assert key == k1 == k2
        for (grant, start, (words, raw)), (_, _, (more, marks)) in zip(
            smaller[:4], larger, strict=True
        ):
            u, x, v, y = grant
            run = w["Replay"](opening, key[0], u, x, v, y)
            for _ in range(3000):
                if any(run.sides[h] == run.lane and run.stock[h] < 3 for h in (u, v)):
                    break
                run.step()
            else:
                raise AssertionError("No small payment")
            paid, before = run.report()
            assert all(a.startswith(b) for a, b in zip(words, paid, strict=True))
            for t in (0, 1):
                assert more[7 * t].startswith(words[7 * t])
                assert marks[t][: len(raw[t])] == raw[t]
                assert raw[t][: len(before[t])] == before[t]
            a, b = map(increases, F["clip"](before, start))
            done = [j for j in range(4, 545, 3) if j in a and j - 2 in b]
            assert done == list(
                range(4, 544 if (u, v) in ((3, 38), (21, 10)) else 545, 3)
            )
            fixed += len(done)
    assert fixed == 1444
    print("Pairs before either donor first pays fewer than three", fixed)


def check():
    prefix(panel(3120), panel(1820))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
