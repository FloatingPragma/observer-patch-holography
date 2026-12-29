"""Check the positive probe reversal and two work-preserving impulse attributions."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE / "read.py"))
BEARING = run_path(str(HERE.parents[1] / "bearings/read.py"))


def add(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b, strict=True))


def main():
    science = LIVE["load"](HERE.parents[1] / "books.json.gz")
    survey = LIVE["load"](HERE.parents[1] / "bearings/books.json.gz")
    live = LIVE["load"](HERE / "books.json.gz")
    local = LIVE["load"](HERE / "load.json.gz")
    near, priority = (
        {int(k): v for source in (live, local) for k, v in source[key].items()}
        for key in ("near", "priority")
    )
    for port, fork in ((2, 1896), (4, 1960)):
        arm = live["rows"][f"{port}/1/hit"]["live"]["result"]
        alt = local["rows"][f"{port}/1/preturn"]["live"]["result"]

        def routes(row):
            (one,), amb, *_ = LIVE["FOLLOW"](row, near, priority)
            assert not amb
            return one[1]

        target, driver, probe = routes(arm)
        assert len(probe) >= 3 and probe[0] == probe[2] != probe[1]
        target2, substitute, probe2 = routes(alt)
        assert (
            target == target2
            and probe == probe2
            and substitute == driver[driver.index(probe[1]) :]
        )
        legs = BEARING["directions"](science, port, fork)
        for route, expected in ((target, legs[:2]), (driver, legs[1:])):
            i = route.index(fork)
            assert (route[i - 1], route[i + 1]) == expected
        raw = BEARING["matrix"](science, survey, port, fork, 0, 1, legs)
        assert all(raw[i][i] == F(5, 9) for i in range(3))
        gram = [[v / F(5, 9) for v in row] for row in raw]
        assert gram == [[1 if i == j else F(2, 5) for i in range(3)] for j in range(3)]

        def dot(a, b):
            return sum(a[i] * gram[i][j] * b[j] for i in range(3) for j in range(3))

        # Unit mass and speed in one illustrative completion. Coordinates give
        # coefficients in the three measured outward unit bearings a,b,c.
        a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)
        change_t, change_d = add(a, b), add(b, c)
        twice_mean_t, twice_mean_d = add(b, a, -1), add(c, b, -1)
        n = add(add(a, b), c)
        assert dot(n, n) > 0 and dot(n, twice_mean_t) == dot(n, twice_mean_d) == 0
        for exchange in ((0, 0, 0), n):
            guide_t, guide_d = add(change_t, exchange, -1), add(change_d, exchange)
            assert (
                add(guide_t, exchange) == change_t
                and add(guide_d, exchange, -1) == change_d
            )
            assert add(guide_t, guide_d) == add(change_t, change_d)
            assert dot(guide_t, twice_mean_t) == dot(guide_d, twice_mean_d) == 0
            assert dot(exchange, twice_mean_t) == dot(exchange, twice_mean_d) == 0
        print(
            f"{fork}: probe {probe[:3]} reverses. Two distinct exchanged impulses preserve both changes, total guide impulse and the four mechanical work contributions."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
