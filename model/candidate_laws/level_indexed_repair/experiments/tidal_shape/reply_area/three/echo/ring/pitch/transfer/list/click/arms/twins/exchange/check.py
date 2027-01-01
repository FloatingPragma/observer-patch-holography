"""Infer the opening on one single. Test the second, both doubles and the blank."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "panel.py"))
C, P, IDS, PAIRS, outside, external = (
    D[k] for k in ("C", "P", "IDS", "PAIRS", "outside", "external")
)
TARGET = (4, 4, 2, 2)
TRIPS = ((8, 10),) * 3 + ((7, 8),)


def read(pair, b, f, start=40):
    h, z = C["stamps"](b, f)
    if pair == PAIRS[1]:

        def reverse(w):
            return [(i, j, k) for i, k, j in w]

        h, z = reverse(z), reverse(h)
    return C["answers"](h, z, start)


def prefix(pair, b, f, n):
    a = external(pair, b, f)

    def cut(w):
        return w[: [i for i, x in enumerate(w) if x >= 3][n - 1] + 1]

    return cut(a[0]), cut(a[3]), cut(a[5]), a[6][:n], a[7][:n]


def inverse(pr, pair, first):
    table = {}
    for h in D["openings"](pair):
        b, _ = C["simulate"](h, pair, pair[:1], 0, pr, 20, first)
        f = C["reports"](pr, b)
        table[prefix(pair, b, f, 3)] = h
    assert len(table) == 81
    return table


def prepare(pair, h, k, pr):
    fill = ((), pair[:1], pair[1:], pair, pair)[k]
    init = [b"" for _ in IDS]
    if k == 4:
        u, v = pair
        i = IDS.index(u)
        d = h[i]
        assert (P["NEAR"][i][d], P["NEAR"][i][(d + 1) % 3]) == (42, v)
        init[i] = bytes([d, (d + 1) % 3])
        init[IDS.index(v)] = bytes([3 + P["slots"](pr)[v].index(u)])
        h = (*h[:i], (d + 2) % 3, *h[i + 1 :])
    return h, fill, init


def audit():
    records = {}
    for pr, src, hand, k, init, sales, tests in D["records"]():
        h, pair = tuple(hand), tuple(src)
        for first, (raw, f) in zip((40, 19), tests, strict=True):
            cases = records.setdefault((pr, pair, first, h), {})
            assert k not in cases
            cases[k] = tuple(map(bytes.fromhex, raw)), f, init, sales
    assert len(records) == 648
    selected = {}
    for pr, pair, first in product((False, True), PAIRS, (40, 19)):
        model = inverse(pr, pair, first)
        for h in D["openings"](pair):
            key = pr, pair, first, h
            cases = records[key]
            assert set(cases) == set(range(5))
            guess = model[prefix(pair, *cases[1][:2], 3)]
            assert h == guess
            answers = []
            final = {}
            for k in range(5):
                b, f, init, sales = cases[k]
                g, fill, logs = prepare(pair, guess, k, pr)
                assert init == [w.hex() for w in logs]
                pred, _ = C["simulate"](g, pair, fill, 0, pr, first=first)
                assert pred == b and C["reports"](pr, pred) == f
                for i, ((u, v), bill) in enumerate(
                    zip((pair, pair[::-1]), sales, strict=True)
                ):
                    forecast, stock = C["quote"](g, fill, [u] * 3 + [v] * 3, pr, pair)
                    assert bill == forecast and final.setdefault(i, stock) == stock
                    assert sum(bill[0]) == 7 - len(fill)
                value = read(pair, b, f)
                assert read(pair, b, f, 104) == value
                answers.append(value)
            periods = tuple(C["period"](v[1]) for v in answers[1:])
            diff = tuple(C["contrast"](v[1], answers[0][1]) for v in answers[1:])
            trips = tuple(v[2] for v in answers[1:])
            a, b = [external(pair, *cases[k][:2]) for k in (1, 2)]
            matches = tuple(
                next(
                    (i + 1 for i, (x, y) in enumerate(zip(left, r)) if x != y),
                    0 if len(left) == len(r) else min(len(left), len(r)) + 1,
                )
                for left, r in zip(a, b, strict=True)
            )
            assert (a == b) == (not any(matches))
            selected[key] = (matches, periods, diff, trips)
    return records, selected


def summary(selected):
    for pr in (False, True):
        covers = Counter()
        good = Counter()
        sizes = Counter()
        for (p, pair, first, h), (m, periods, diff, trips) in selected.items():
            if p != pr:
                continue
            equal = not any(m)
            short = not any(0 < m[i] <= 18 for i in (1, 6, 7))
            assert short == equal
            if equal:
                covers[pair, first] += 1
            sizes["sponsor"] += not any(m[i] for i in (0, 5, 6, 7))
            sizes["books"] += not any(m[:6])
            sizes["17"] += not any(0 < x <= 17 for x in m)
            good["periods"] += periods == TARGET
            good["contrast"] += diff == TARGET
            good["trips"] += trips == TRIPS
            assert equal == ((periods, diff, trips) == (TARGET, TARGET, TRIPS))
        print("Priority", pr, dict(covers), dict(sizes), dict(good), flush=True)
        assert [covers[p, f] for p in PAIRS for f in (40, 19)] == [2, 3, 3, 2]
        assert sizes == {"sponsor": 24, "books": 42, "17": 11}
        assert good == dict(periods=26, contrast=24, trips=10)
        for i, j in combinations(range(8), 2):
            assert (
                sum(
                    not m[i] and not m[j]
                    for (p, *_), (m, *_) in selected.items()
                    if p == pr
                )
                > 10
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records, selected = audit()
    summary(selected)
    print(
        len(records) * 5, "sponsored trials. Both activations, both receipt priorities."
    )
