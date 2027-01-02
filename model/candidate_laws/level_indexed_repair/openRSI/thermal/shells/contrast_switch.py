"""A fixed pair of active intervals gives zero versus full contrast. See CONTRAST_SWITCH.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dark_holds.py"))
S = run_path(str(HERE / "seven.py"))
REPORT = ({135: 150, 132: 147, 129: 144}, {132: 150, 135: 147, 141: 144})


def triggers(side, reports):
    """Use the classifying report of DETUNING, no purchase announcements."""
    for i, value in enumerate(reports, 1):
        if i == (15, 16)[side]:
            r = REPORT[side][value]
            h = 198 - r
            start = (75, 97 - h)[side]
            stops = (start, start + h, start + 78 * (198, r)[side] + side * h)
            assert i < min(stops)
        if i > (15, 16)[side] and i in stops:
            yield i


def replay(trial):
    r, (f, g) = D["unpack"](trial)
    delta = 198 - r
    assert delta in (48, 51, 54)
    (_, _, *laps), _ = trial
    events = []
    for side in range(2):
        raw = (v for _, m in laps for v in m[side])
        events.append(list(triggers(side, raw)))
    (i, u, end_a), (j, v, end_b) = events
    assert (i, u, end_a) == (75, 75 + delta, 75 + 78 * 198)
    assert (j, v, end_b) == (97 - delta, 97, 97 + 78 * r)
    assert (f[i - 1], f[i], f[u - 1], f[u]) == (91 - delta, 91 - delta, 88, 91)
    assert (g[j - 1], g[j], g[v - 1], g[v]) == (74, 77, 77 + delta, 77 + delta)
    for p, q in ((20, 19), (79, 77)):
        a, b = [D["build"](marks, p, q)[0] for marks in (f, g)]
        A, B = p * 198 + q * r, p * r + 198 * q
        # Demonstrate admissible dates with aligned last receipts.
        x = [(t + 2 * q) * B for t in a]
        y = [(t + 4 * q) * A for t in b]
        for n in range(1, 105):
            assert x[198 * n] == y[r * n] == n * A * B
        assert all(x[h] > y[m] for h, m in enumerate(f) if m > 0)
        assert all(y[h] > x[m] for h, m in enumerate(g) if m > 0)
        tau = (p + q) * delta
        assert a[u] - a[i] == b[v] - b[j] == tau
        assert a[end_a] - a[i] == 78 * A and b[end_b] - b[j] == 78 * B + tau
        diff = (a[end_a] - a[i]) - (b[end_b] - b[j])
        assert diff == (tau if p == 20 else 0)
        assert a[79 * 198] - a[198] - (b[79 * r] - b[r]) == (2 if p == 20 else 1) * tau
        # Spread per receipt price on the two incoming links.
        loss = F((111 * 198 - 141 * r) * (p * p - q * q), p * (r * p + 198 * q))
        assert loss > 0
        if r == 144:
            assert (loss > F(1, 4)) == (p == 20)
            assert loss == (F(403, 820) if p == 20 else F(9672, 493 * 79))
    return delta


def local_bracket(trials):
    g4, g7 = (D["unpack"](trials[r - 1])[1][1] for r in (4, 7))
    assert g4[6:9] == [2, 2, 5] and g7[6:9] == [2, 5, 5]
    x, y = F(20, 97), F(79, 389)
    assert x - y > F(3, 1000)

    def lag(f):
        return (389 * f - 79) / (1 + f)

    assert lag(x) - lag(y) == 468 * (x - y) / ((1 + x) * (1 + y))
    for p, q, f, target in ((20, 19, x, 1), (79, 77, y, 0)):
        a, left = D["build"](g4, p, q)
        b, right = D["build"](g7, p, q)
        assert a[6] == b[6] and a[8] == b[8] == 8 * p + 5 * q
        assert (left[a[8]], right[b[8]]) == (1, 0)
        assert F(a[7] - a[6], a[8] - a[6]) == f
        assert F(b[7] - b[6], b[8] - b[6]) == 1 - f
        c = (1 - 2 * f) / (3 * f)
        assert c == F(q, p)
        assert lag(f) == 78 * (1 - c) / (1 + c) - 1 == target
        for r in (144, 147, 150):
            assert (198 + c * r) / (r + 198 * c) == F(198 * p + q * r, r * p + 198 * q)


def launch_ratios():
    for p, q, expected in [
        (
            20,
            19,
            (
                F(690672179187, 1394182660868),
                F(701948273328, 1415481930353),
                F(1107, 2234),
            ),
        ),
        (
            79,
            77,
            (F(504356083929, 1017823541882), F(4202120025, 8475775322), F(4437, 8953)),
        ),
    ]:
        xs = [F(198 * p + r * q, r * p + 198 * q) for r in (144, 147, 150)]
        assert xs[0] > xs[1] > xs[2] > 1
        for k, weight in zip((2, -2, 1), expected, strict=True):
            a, b, c = [x**k for x in xs]
            assert weight == (b - c) / (a - c)
        u, v, _ = expected
        assert u / v == (xs[1] / xs[0]) ** 2
        assert (u < F(49546, 100000)) == (v > F(49584, 100000)) == (p == 20)


def check():
    launch_ratios()
    rows = S["S"]["T"]["READ"](HERE / "seven.json.gz", S["DIGEST"])
    assert [key for key, *_ in rows] == [
        [priority, 0, 0, 0, 113, 118] for priority in (False, True)
    ]
    for key, *trials in rows:
        local_bracket(trials)
        assert [replay(t) for t in trials] == [48, 51, 51, 54, 54, 54, 54]
        print(
            "Reversed",
            key[0],
            "all seven. Lag in binary-test intervals: 20:19 = 1, 79:77 = 0.",
        )
    # Conservative synthetic errors on amplitude, including path control.
    e = F(1, 100)
    assert 4 * e * (1 - e) < F(1, 5) ** 2
    assert (F(1, 5) + F(1, 20)) ** 2 + F(1, 50) == F(33, 400)
    assert (1 - F(1, 20)) ** 2 - F(1, 50) == F(353, 400)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    check()
