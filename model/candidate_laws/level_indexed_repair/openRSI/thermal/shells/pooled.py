"""Exact joint price obstruction on purchases 1 through 6. See POOLED.md."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Row, 19 receipt, 40 receipt, weight. Positive means 40 precedes 19.
PATHS = (
    (1, 22, 19, 238),
    (1, 27, 22, 625),
    (1, 77, 46, 340),
    (1, 81, 49, 283),
    (1, 198, 151, -840),
    (1, 990, 751, -646),
    (4, 1158, 850, 332),
    (4, 65, 37, -11),
    (4, 198, 145, -321),
    (6, 1158, 850, 955),
    (6, 198, 145, -955),
    (7, 168, 130, 567),
    (7, 1055, 757, -567),
)


def check(directory=HERE):
    s = run_path(str(directory / "six_cuts.py"))
    data = s["READ"](directory / "six_cuts.json.gz", s["DIGEST"])
    assert [key for key, *_ in data] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    assert Q(102062, 100000) ** 2 < Q(25, 24) < Q(102063, 100000) ** 2
    for (rev, *_), *rows in data:
        costs = Counter()
        offsets = Counter()
        cuts = []
        for k in (1, 4, 6, 7):
            row = rows[k - 1]
            grant, start, *laps = row
            R = 150 if k == 1 else 144
            assert s["verify"](row, rev) == (198, R)
            f, g = [
                [0] + [mark - start[1 - i] for _, raw, *_ in laps for mark in raw[i]]
                for i in (0, 1)
            ]
            for h, i, j, w in PATHS:
                if h != k:
                    continue
                if w > 0:
                    assert f[i] >= j
                elif g[j] < i:
                    assert (
                        i % 198 == 0 and (j - 1) % R == 0 and i // 198 == (j - 1) // R
                    )
                    cuts.append((k, i // 198))
                offsets[k] += w
                for site, last, marks, weight, surd in [
                    (19, i, f, w, 0),
                    (40, j, g, -w, int(k != 1)),
                ]:
                    for t in range(2, last + 1):
                        costs[site, t % 3, marks[t] - marks[t - 1], surd] += weight
        assert not any(offsets.values())
        assert cuts == [(1, 1), (1, 5), (4, 1), (6, 1)]
        zero = set()
        ratios = []
        for site, i, step in sorted(set(k[:3] for k in costs)):
            a = costs[site, i, step, 0]
            b = costs[site, i, step, 1]
            if a == b == 0:
                zero.add((site, i, step))
            else:
                assert all(100000 * a + k * b < 0 for k in (102062, 102063))
                if site == 40:
                    assert b < 0
                    ratios.append(Q(a, -b))
                else:
                    assert b == 0 and a < 0
            if not rev:
                print(site, i, step, a, b)
        assert zero == {(19, 0, 2)}
        assert max(ratios) == Q(56581, 55446) and max(ratios) ** 2 < Q(25, 24)
        print("Reversed", rev, "offsets vanish, active coefficients all negative.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
