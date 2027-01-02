"""Two local contrast channels on fixed receipt numbers. See RECIPROCAL.md."""

from fractions import Fraction as F
from itertools import count, islice
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
START = (19, 2)
PRICES = ((20, 19), (79, 77))


def train(words, side):
    """Freeze two lists from normal intake rows 1, 2, 4 before using any test word."""
    selected = [words[k - 1] for k in (1, 2, 4)]
    periods = [(198, r)[side] for r, _ in selected]
    samples = [pair[side] for _, pair in selected]
    first = START[side] + 3

    def take(advance, size):
        candidates = (
            i
            for i in count(first)
            if all(i % n >= 8 for n in periods)
            and all(m[i + 1] - m[i] == advance for m in samples)
        )
        return tuple(islice(candidates, size))

    a, b = take(0, 308), take(3, 80)
    assert not set(a).intersection(b)
    assert (a[-1] + 1, b[-1] + 1) == ((451, 357), (833, 237))[side]
    return a, b


def lags(gaps, i, gates):
    a, b = gates
    tau = sum(gaps[i : i + 3])
    y = sum(gaps[t] for t in a) - sum(gaps[t] for t in b)
    return F(y + tau, tau), F(y, tau)


def replay(words, menus):
    assert [r for r, _ in words] == [150, 147, 147, 144, 144, 144, 144]
    for row, (_, pair) in enumerate(words, 1):
        for side, (m, (a, b)) in enumerate(zip(pair, menus, strict=True)):
            i = START[side]
            dm = [right - left for left, right in zip(m, m[1:])]
            assert dm[i - 1 : i + 3] == [0, 0, 0, 3]
            assert all(dm[k] == 0 for k in a) and all(dm[k] == 3 for k in b)
            assert a[-1] + 1 <= (198, 144)[side] * 6
            for p, q in PRICES:
                gaps = [p + q * x for x in dm]
                assert min(gaps) > 0
                x, y = lags(gaps, i, (a, b))
                assert (x, y) == ((1, 0) if p == 20 else (0, -1))
                assert x == F(77 * p - 79 * q, p + q) and y == x - 1
                if side == 1 and row in (4, 7):
                    # Both starts of the replacement train follow the diagnostic.
                    assert m[6:9] == ([2, 2, 5] if row == 4 else [2, 5, 5])
                    f = F(gaps[6], gaps[6] + gaps[7])
                    if row == 7:
                        f = 1 - f
                    assert x == (389 * f - 79) / (1 + f)
                    alt = ((6,) + a[1:], (7,) + b[1:])
                    u, v = lags(gaps, i, alt)
                    shift = F(2 * q, p + q) if row == 7 else 0
                    assert u - x == v - y == shift
                    if row == 7:
                        assert shift == (F(38, 39) if p == 20 else F(77, 78))


def check(folder=HERE):
    seven = run_path(str(folder / "seven.py"))
    unpack = run_path(str(folder / "dark_holds.py"))["unpack"]
    data = seven["S"]["T"]["READ"](folder / "seven.json.gz", seven["DIGEST"])
    assert [key for key, *_ in data] == [
        [priority, 0, 0, 0, 113, 118] for priority in (False, True)
    ]
    base = [unpack(t) for t in data[0][1:]]
    menus = [train(base, side) for side in (0, 1)]
    for key, *trials in data:
        replay([unpack(t) for t in trials], menus)
        print("Reversed", key[0], "seven rows. End receipts 451 and 833.")
    print("Local X,Y lags in diagnostic units for 20:19 (1,0) and 79:77 (0,-1).")
    print("At 40 control shifts on row 4 = 0, row 7 = 38/39 or 77/78.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    check()
