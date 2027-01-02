"""Bounds on the shortest complete comparison at one step per two closes."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path


M = run_path(str(Path(__file__).with_name("mount.py")))
norm = M["norm"]


def wait(x, y):
    # Solve |x+k|, |y| and |x+y+k| <= 2k for the first integer k.
    return max(x, x+y, (abs(y)+1)//2, (2-x)//3, (2-x-y)//3)


def shorter():
    # A circuit in at most ten appointments has every side at most 15.
    # This includes the return by way of the other two sides.
    steps = {}
    for x in range(-15, 16):
        for y in range(-15, 16):
            if not 0 < norm((x, y)) <= 15:
                continue
            k = wait(x, y)
            assert norm((x+k, y)) <= 2*k
            assert norm((x+k-1, y)) > 2*(k-1)
            steps[x, y] = (k, wait(-x, -y))
    best = [None, None]
    for (x, y), (a, ar) in steps.items():
        for (u, v), (b, br) in steps.items():
            w = -x-u, -y-v
            if w not in steps:
                continue
            c, cr = steps[w]
            if ar+br+cr < a+b+c+3:
                continue
            length = max(norm((x, y)), norm((u, v)), norm(w))
            for i, size in enumerate((a+b+c, length)):
                if best[i] is None or size < best[i]:
                    best[i] = size
    return best


def slack(path, scale, times):
    def point(role, k):
        x, y = M["PANEL"][role]
        return scale*x+k, scale*y

    result = []
    for ((i, k), (j, h)) in pairwise(zip((i for i, _ in path), times, strict=True)):
        x, y = point(i, k)
        u, v = point(j, h)
        result.append(2*(h-k)-norm((u-x, v-y)))
    return result


def check():
    assert shorter() == [11, 7]
    assert slack(M["GO"], 1, (0, 2, 4, 11)) == [0, 0, 0]
    assert slack(M["BACK"], 1, (0, 2, 6, 11)) == [-1, -1, -1]
    assert slack(M["GO"], 4, (0, 9, 18, 47)) == [2, 2, 1]
    assert slack(M["BACK"], 4, (0, 8, 26, 47)) == [-4, -2, -3]
    print("Minimum appointments 11, minimum longest side 7. Scaled margins checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
