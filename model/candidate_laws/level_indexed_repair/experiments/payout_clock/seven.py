"""Check both gain tests, allowing nonzero widths of the two balance windows."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

N = run_path(str(Path(__file__).with_name("nested.py")))
I, O = N["INNER"], N["OUTER"]
DIGEST = "0611a4cde48cf44210570307da3426b39a1195b5a934e39ff8ebd33c0d6f33fb"


def initial(u, i, j, k, opening):
    hands = opening.copy()
    hands.update({4361: 1, 4410: 0, 4478: 1})
    hands[4363] = max(0, -i-1)
    hands[4378] = min(2, max(0, 1-i))
    hands[4366] = 0 if i < 2 else 4-i
    hands[4455] = 1 if j == -3 else 0 if j == -2 else 2
    hands[4450] = 1 if j < 0 else 0 if j == 0 else 2
    hands[4405] = 0 if j < 2 else 4-j
    if u == O:
        if k <= -4:
            hands[4447] = 0 if k == -6 else 2
        if k in (-3, -2):
            hands[4444] = int(k == -3)
        if k in (-1, 0, 1):
            hands[4435 if k == -1 else 4524] = 2 if k == 1 else 0
        if k == 2:
            hands[4430] = 0
        if k in (-5, 1, 3, 5, 6):
            hands[4425] = 1 if k < 5 else 2
        if k == 6:
            hands[4514] = 2
    return hands


def sign(x):
    return int(x > 0) - int(x < 0)


def verify_windows(scores, x, y, ref, gain, inner, outer):
    for (u, i, j, k), result in scores.items():
        d = x(i) - y(j) if u == I else ref(k) - x(i) - gain*y(j)
        width = inner if u == I else outer
        assert (0 if abs(d) <= width else sign(d)) == result


def examples(short, long):
    for step in (Q(0), Q(1, 2), 1 - Q(1, 10**6)):
        c = 1 / (1 + step)
        d = 1 + step
        verify_windows(short, lambda i: i, lambda j: c*j, lambda k: d*k,
                       d/c, 1-c, step)
        verify_windows(short, lambda i: c*i, lambda j: j, lambda k: c*k,
                       c/d, 1-c, step*c/d)
        r = 1 + step/2
        w = 3*(r-1)/2

        def uneven(i):
            return r*i - sign(i)*w

        verify_windows(long, uneven, lambda j: j, lambda k: r*k, r, w, w)
        verify_windows(long, lambda i: i, uneven, lambda k: k, 1/r, w, w/r)


def sampling(scores):
    """Fixed sampling intervals at both receivers, including near each limit."""
    for t in (Q(0), Q(1, 7), Q(1, 6) - Q(1, 10**6)):
        for t_x, t_y, g_x, g_y in (
            (1+t, 1-t, (1-t)/(1+t), 1/(1-t)),
            (1-t, 1+t, 1/(1-t), (1-t)/(1+t)),
        ):
            assert Q(25, 42) < g_y/g_x < Q(42, 25)
            for (u, i, j, k), result in scores.items():
                x, y = t_x*i, t_y*j
                a, b = (x, y) if u == I else (Q(k), g_x*x+g_y*y)
                assert abs(a-round(a)) < Q(1, 2) and abs(b-round(b)) < Q(1, 2)
                assert sign(round(a) - round(b)) == result


def check():
    f = N["F"]
    links, hand, _, excluded, _ = f["opening"]()
    short = f["read"]("nested", "779c30aacfa0ddd812444b322d485e47a5a4bb7b839817430740e489db4a1890")
    previous = N["verify_cases"](short[0], links, hand, excluded, False)
    first, second = f["read"]("seven", DIGEST)
    scores = N["verify_cases"](first, links, hand, excluded, False, initial, 6)
    assert scores == N["verify_cases"](second, links, hand, excluded, True, initial, 6)
    assert len(scores) == 686
    for i, j in product(range(-3, 4), repeat=2):
        assert scores[I, i, j, 0] == sign(i-j)
        for k in range(-6, 7):
            assert scores[O, i, j, k] == sign(k-i-j)
    examples(previous, scores)
    sampling(scores)
    return Counter((u, score) for (u, *_), score in scores.items())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Measurements by receiver and sign", check())
