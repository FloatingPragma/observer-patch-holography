"""Two return deadlines on 19's own signed book and a free-relay control."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def deadlines():
    menu = run_path(str(Path(__file__).with_name("menu.py")))
    base, x = menu["BASE"], menu["PANEL"]
    t, c, u = [base[k] for k in "TCU"]
    counts = Counter()
    for panel, rows in enumerate(
        (t["records"](), c["records"](), u["records"](t), x["records"]())
    ):
        for row in rows:
            books = base["decode"](row)
            arriving, paying = base["groups"](books[8], row[6], 8)
            assert len(arriving) == 200 and all(19 in part for part in arriving)
            sent = base["occurrences"](paying, 19)
            # Count 19's issues to 8 before each return to 19.
            issued, spans = 0, []
            for code in books[19]:
                if code == -8:
                    issued += 1
                if code == 8:
                    spans.append(issued)
            assert issued == 200
            assert (
                bytes.fromhex(row[7][0]).replace(b"\x03", b"") == bytes(range(3)) * 200
            )
            trips = list(zip(sent, spans, strict=True))
            mark = spans[41 + 2 * row[1]]
            assert 0 <= row[1] <= 17
            assert mark == 82 + 4 * row[1] and mark < 152
            assert trips[0] == (3, 3) and trips[-2:] == [(198, 198), (200, 200)]
            assert len(trips) == (101 if panel == 3 else 102)
            assert all(i == j for i, j in trips)
            assert sent == sorted(set(sent))
            counts[panel] += 1
    print("Causal returns after triples 3 and 198", counts)
    assert counts == {0: 384, 1: 64, 2: 256, 3: 288}


def intersections():
    # Test the geometrical integral only, on prescribed piecewise constant F.
    # Each period has unit proper duration. Include both feasible and
    # infeasible controls and all potential deadlines from 3 through 198.
    decisions = Counter()
    for f in (Q(1), Q(1001, 1000), Q(101, 100), Q(5, 4), Q(2)):
        for start in (4, 82, 152, 197):
            u, j = {3: Q(0)}, {3: Q(0)}
            for i in range(3, 199):
                rate = f if i >= start else Q(1)
                u[i + 1] = u[i] + rate
                j[i + 1] = j[i] + 1 / rate
            lo = [u[i] - j[i + 1] for i in range(3, 199)]
            hi = [u[i + 1] - j[i] for i in range(3, 199)]
            assert lo == sorted(lo) and hi == sorted(hi)
            slack = min(hi) - max(lo)
            assert slack == 1 + 1 / f - (198 - start) * (f - 1 / f)
            if slack >= 0:
                c = (lo[-1] + hi[0]) / 2
                for i in range(3, 199):
                    # Two coordinate intervals have a common v at relay 8.
                    assert max(u[i], j[i] + c) <= min(u[i + 1], j[i + 1] + c)
            else:
                assert lo[-1] > hi[0]
            # A supported relay at chart distance 1/2 always has time.
            assert all(u[i + 1] - u[i] >= 1 for i in range(3, 199))
            decisions[slack >= 0] += 1
    assert all(decisions[k] for k in (False, True))
    print("Free relay feasible", decisions[True], "excluded", decisions[False])


def exp_interval(t):
    # Beyond degree eight the absolute terms shrink by at least a factor
    # two. Bound the tail on either side even for a negative argument.
    assert abs(t) < 1
    total = term = Q(1)
    for k in range(1, 9):
        term *= t / k
        total += term
    error = 2 * abs(term * t / 9)
    return total - error, total + error


def strength():
    x = Q(1, 1080)
    assert 2116 * x > 1 + 1 / (1 + 46 * x)
    for n in (1080, 1081):
        x = Q(1, n)
        a, b = exp_interval(46 * x)
        c, d = exp_interval(-47 * x)
        if n == 1080:
            assert a + c > 2 + x
        else:
            assert b + d < 2 + x

    # Integrate twice with q''=g/2. Independently accumulate the
    # integral of 2q and the weighted source contribution.
    bins = [(4, 82, 0), (82, 84, 1), (84, 147, 0), (147, 152, 3), (152, 198, 0)]
    for q0, v0 in ((0, 0), (Q(1, 3), Q(1, 7))):
        q, v = q0, v0
        cost, source = 0, 2 * q0 * 194 + v0 * 194**2
        for a, d, g in bins:
            h = d - a
            cost += 2 * q * h + v * h**2 + Q(g * h**3, 6)
            q += v * h + Q(g * h**2, 4)
            v += Q(g * h, 2)
            source += Q(g * ((198 - a) ** 3 - (198 - d) ** 3), 6)
        assert cost == source
    print("Threshold bracket and both source integrals verified")


def intercept():
    folder = (
        Path(__file__).resolve().parents[3] / "experiments/tidal_shape/registration/sky"
    )
    sky = run_path(str(folder / "track.py"))
    ks = (Q(15, 20), Q(16, 20), Q(18, 20))
    x = Q(1, 8)
    base = tuple(8 * sky["g"](k, x) for k in ks)
    assert max(base) < 0 and min(base) > -805
    for scale, origin in ((Q(1), 0), (Q(7, 11), Q(16, 3)), (Q(341), -300)):
        times = [origin + scale * t for t in base]
        _, epoch, tilt = sky["fit"](ks, times)
        assert (epoch, tilt) == (origin, x)
        for age, weak, strong in (
            (1300, True, True),
            (1200, True, False),
            (1000, False, False),
        ):
            r, s = origin - scale * age, origin - scale * (age - 195)
            assert r < s < min(times)
            ratio = (epoch - r) / (s - r)
            assert (ratio > Q(270, 49)) == weak
            assert (ratio > Q(25, 4)) == strong
    assert Q(1080, 196) == Q(270, 49)
    assert 47 - Q(2116, 92) == 24
    cutoff = 1 + Q(1080, 196) * (1 - Q(1, 46) - Q(24, 1080))
    assert cutoff == Q(7064, 1127) > Q(25, 4)
    print("Three clock calibrations keep all three pairs of sky decisions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    intersections()
    strength()
    intercept()
    deadlines()
