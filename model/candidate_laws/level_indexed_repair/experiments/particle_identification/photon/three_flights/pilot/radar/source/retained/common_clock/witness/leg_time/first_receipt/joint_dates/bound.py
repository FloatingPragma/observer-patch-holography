"""Bound the guide period using the two receivers that count F's payments."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIRST = HERE.parent
TRAIN = run_path(str(HERE / "train.py"))
SOURCE = run_path(str(FIRST / "read.py"))
ARMS = SOURCE["m"]["TRAIN"] / "on_ticket/outside/arms"
F, R, B = (TRAIN[name] for name in ("F", "R", "B"))


def measured_period_ceiling():
    # The complete radius-60 order bounds the common period even if
    # all other panels are omitted. No uniform F clock is assumed.
    clock = run_path(str(ARMS.parent / "read.py"))
    full = SOURCE["load"](ARMS.parent / "books.json.gz")["60/1/6/three"]["full"]
    bounds = {int(u): rows for u, rows in full["bounds"].items()}
    interval = clock["INTERVAL"](clock["precedences"](bounds, R, B))
    assert interval == (Q(301, 302), Q(303, 302))
    return interval[1]


def check():
    b_ceiling = measured_period_ceiling()
    t, m, _, length = SOURCE["guides"]()["1/4/2/189"]
    assert (t, m) == (24, 47)
    for win in (0, 1):
        words, _, events, writes, squares = TRAIN["panel"](FIRST, ARMS, win)
        _, _, _, priced = TRAIN["transfers"](words, events, writes, squares)
        legs = TRAIN["CHAIN"]
        k5, _ = SOURCE["length_bounds"]([priced[leg] for leg in legs])
        k4, _ = SOURCE["length_bounds"]([priced[leg] for leg in legs[1:]])

        def tick(u, n):
            return [i for i, v in enumerate(words[u], 1) if v == -F][n - 1]

        def matched(u, i, v, j):
            assert words[u][i - 1] == v and words[v][j - 1] == -u
            assert words[u][:i].count(v) == words[v][:j].count(-u)

        assert (tick(B, 7), tick(B, 9)) == (42, 54)
        matched(B, 43, F, 44)
        assert 44 < legs[0][0][1] and legs[-1][1] == (B, 54)
        assert (tick(R, 8), tick(R, 10)) == (46, 58)
        assert legs[0][1] == (R, 46) and TRAIN["WAITS"][-1][1] == (B, 55)
        matched(B, 55, F, 56)
        matched(F, 59, R, 58)
        assert tick(R, 9) == 50 and legs[3][0] == (R, 52)
        matched(F, 47, R, 46)
        matched(R, 52, F, 53)
        matched(F, 54, B, 54)
        # Leg 1 fits B7 -> R8. Legs 4 and 5 fit R9 -> B9.
        # Adding cancels the R/B phase and leaves exactly 2b - 1.
        k145, _ = SOURCE["length_bounds"]([priced[legs[i]] for i in (0, 3, 4)])
        gain = min(2 * b_ceiling / k5, (2 * b_ceiling - 1) / k145)
        # parent train() checks the serial chain through the intermediate returns.
        # g K5 < 2b. Five waits of mean s and four legs give 5s + g K4 < 2.
        # Guide assumption: exact travel gL, same mean service s.
        excess = max(Q(0), length - Q(m, 5) * k4)
        cap = (Q(2 * m, 5) + gain * excess) / (t - 1)
        assert cap < (Q(965870, 1000000), Q(966227, 1000000))[win]
        # Next independent request: F writes bit 2 after entry 57. It
        # reaches R for the first time at R10. Unlike the first five
        # transfers, this receipt serves as a tick on R's own clock.
        last = ((F, 59), (R, 58))
        assert [F, 2, 57] in writes and last in priced
        assert events[F][58][1] & events[R][57][1] & 2
        assert all(not bits & 2 for _, bits in events[R][:57])
        assert not any(u == R and after < 58 and bits & 2 for u, bits, after in writes)
        k46, _ = SOURCE["length_bounds"]([priced[p] for p in [*legs[3:], last]])
        k26, _ = SOURCE["length_bounds"]([priced[p] for p in [*legs[1:], last]])
        # The last three legs fit R9..R10, and all five waits plus five
        # legs fit R8..R10. This bound requires only a uniform R clock.
        extra = max(Q(0), length - Q(m, 5) * k26)
        cap_one_clock = (Q(2 * m, 5) + extra / k46) / (t - 1)
        assert cap_one_clock < (Q(828543, 1000000), Q(828898, 1000000))[win]
        print(
            f"Pricing the next new bit too: guide period < {float(cap_one_clock):.12f} R periods"
        )
        print(
            f"Window {win}, g < {float(gain):.12f}, guide period in R periods < {float(cap):.12f}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    SOURCE["train"]()
    check()
