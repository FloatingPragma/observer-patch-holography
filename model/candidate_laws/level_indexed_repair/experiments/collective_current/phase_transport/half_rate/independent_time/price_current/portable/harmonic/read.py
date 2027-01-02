"""Check the current and its squared contrast separately on the four marked panels."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "check.py"))
P = B["P"]


def patterns(seq):
    words = Counter(seq[i : i + 8] for i in range(4))
    assert words == Counter(seq[i : i + 8] for i in range(1, 5))
    return words == Counter(seq[i : i + 8][::-1] for i in range(4))


def corr(values):
    return tuple(
        Fraction(sum(values[i] * values[i + k] for i in range(4)), 4) for k in range(9)
    )


def summary():
    rows = B["load"](HERE.parent / "turns.json.gz", B["DIGEST"])
    prices = {(a, b, i): tuple(sum(t[2][0]) for t in sales) for a, b, i, sales in rows}
    assert len(prices) == 384
    for key, raw in sorted(P["load"]().items()):
        level, a, b = map(int, key.split("/"))
        if level != 202:
            continue
        counts = Counter()
        later = Counter()
        pooled = Counter()
        for i, trial in enumerate(P["trials"](raw)):
            m, n = prices[a, b, i]
            g = 12 - m - n
            # Forecast both complete correlations from the bills alone.
            linear = tuple((0, (1, 0, -1, 0)[k % 4], (-1) ** k)[g] for k in range(9))
            squared = tuple((0, (-1) ** k, 1)[g] for k in range(9))
            pairs = B["M"]["currents"](level, b, trial)
            r = tuple(x - y for x, y in pairs)
            s = tuple(x * x - y * y for x, y in pairs)
            assert len(s) == len(r) == 16
            assert patterns(r) and patterns(s)
            assert patterns(tuple(zip(r, s, strict=True))) == (g != 1)
            assert corr(r) == linear and corr(s) == squared
            assert all(s[j] == -r[j] * r[j + 1] for j in range(11))
            if g == 1:
                for k in range(9):
                    assert sum(r[j] * s[j + k] for j in range(4)) == 0
                    assert sum(s[j] * r[j + k] for j in range(4)) == 0
                assert all(
                    s[j] * r[j] * r[j + 1] == -1 and s[j] * r[j] * r[j - 1] == 1
                    for j in range(1, 11)
                )
            assert all(
                r[j + 2] == 2 * (1 - g) * r[j + 1] - r[j] for j in range(10) if g
            )
            # Site reflection needs C(0)C(2) >= C(1)^2. Bond reflection needs C(1) >= 0.
            assert linear[0] * linear[2] - linear[1] ** 2 == (-1 if g == 1 else 0)
            assert (linear[1] < 0) == (g == 2)
            assert (squared[1] < 0) == (g == 1)
            assert squared[0] * squared[2] - squared[1] ** 2 == 0
            # The far endpoints at lags 4 to 8 lie in P7 to S10.
            pooled.update(dict(enumerate(corr(r))))
            counts[g] += 1
            for j in range(12, 16):
                later["pair", j] += pairs[j] != pairs[j - 4]
                later["linear", j] += r[j] != r[j - 4]
                later["squared", j] += s[j] != s[j - 4]
        assert counts == {0: 37, 1: 5, 2: 54}
        assert [pooled[k] for k in range(9)] == [59, -54, 49, -54, 59, -54, 49, -54, 59]
        misses = {
            name: [later[name, j] for j in range(12, 16)]
            for name in ("pair", "linear", "squared")
        }
        assert misses == {
            "pair": [0, 0, 28, 49],
            "linear": [0, 0, 28, 38],
            "squared": [0, 0, 28, 49],
        }
        assert max(abs(pooled[k] / 96 - Fraction(5, 192)) for k in pooled) == Fraction(
            113, 192
        )
        print(key, counts, misses)
    assert corr((3, -1, -1, -1) * 3) == (3, -1, -1, -1, 3, -1, -1, -1, 3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    summary()
