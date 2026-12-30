"""Compare the existing optical gain with a strict time bound and with integer resolution."""

from fractions import Fraction as Q
from itertools import pairwise
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AP = HERE.parents[1] / "echo/aperture"
A = run_path(str(AP / "read.py"))
J, L, load = A["J"], A["L"], A["load"]
SOURCE = A["SOURCE"]
TRAIN = run_path(str(HERE.parent / "common.py"))
F, R, P = TRAIN["F"], TRAIN["R"], TRAIN["P"]
S = 10**12


def root(q):
    assert q > 0
    z = isqrt(q.numerator * S * S // q.denominator)
    return Q(z, S), Q(z + 1, S)


def length(path, cols):
    def price(i, j):
        return Q(cols[i][i] + cols[j][j] - cols[i][j] - cols[j][i], 288)

    return tuple(map(sum, zip(*(root(price(i, j)) for i, j in pairwise(path)))))


def bound():
    data = load(HERE.parent / "survey.json.gz")
    values = set()
    for key, row in data.items():
        if not key.endswith("/period"):
            continue
        chart = {int(u): c for u, c in row["chart"].items()}
        price = TRAIN["WORK"]["table"](
            {"books": row["cuts"]}, TRAIN["SITES"], chart, -1, 96
        )
        values.add(price[F, R])
    assert values == {Q(193, 288)}
    for rev in (0, 1):
        stem = f"{rev}/2/three/"
        row = data[stem + "prompt"]
        # The priced copy and prompt copy have the same unlabelled service.
        assert TRAIN["strip"](data[stem + "period"]["cuts"]["zero"]) == TRAIN["strip"](
            row["cuts"]["zero"]
        )
        ev = TRAIN["decode"](row, row["cuts"]["zero"])

        def tick(u, peer, mask, clock):
            i = next(i for i, (d, t) in enumerate(ev[u]) if d == peer and t & mask)
            return sum(d == -clock for d, t in ev[u][: i + 1])

        for bit, k in ((1, 8), (2, 10)):
            assert tick(F, R, bit, P) == tick(R, -F, bit, F) == k
        assert tick(R, F, 4, F) == tick(F, -R, 4, P) == 9
    return root(values.pop())


def inner_loop():
    B = TRAIN["B"]
    check = run_path(str(HERE / "read.py"))
    data = load(HERE.parent / "survey.json.gz")
    bids = load(HERE / "purchases.json.gz")
    for rev in (0, 1):
        stem = f"{rev}/2/three/"
        for wait in ("plain", "prompt"):
            key = stem + wait
            row = data[key]
            chart = {int(h): v for h, v in row["chart"].items()}
            books = dict(bids[key], zero=row["cuts"]["zero"])
            assert all(
                all(t[h].startswith(s) for h, s in row["books"].items())
                for t in books.values()
            )
            ds = TRAIN["WORK"]["table"]({"books": books}, [F, R, B], chart, -1, 96)
            assert (ds[F, R], ds[F, B]) == (Q(193, 288), Q(2, 3))
            if wait == "plain":
                plain = books
            else:
                assert all(TRAIN["strip"](v) == plain[k] for k, v in books.items())
        ev = TRAIN["decode"](row, books["zero"])
        w = TRAIN["directions"](ev)
        order, pred = check["order"](w)
        # Zero-based entries. The buyer has read F's ninth payment
        # before paying F for the tenth time.
        assert w[F][52:57] == [-R, B, -R, -B, -P]
        assert w[B][53:55] == [-F, F]
        assert (F, 53) in pred[B, 53] and (B, 54) in pred[F, 55]
        assert w[F][:54].count(B) == 9 and w[B][:55].count(F) == 10
        assert w[F][:57].count(-P) == 10 and w[R][:50].count(-F) == 9
        assert (R, 51) in pred[F, 52] and w[R][49] == -F
        assert next(i for i, (d, t) in enumerate(ev[F]) if d == -R and t & 4) == 52
        assert next(i for i, (d, t) in enumerate(ev[R]) if d == F and t & 4) == 51
        assert (F, 46) in pred[R, 45] and (F, 58) in pred[R, 57]
        # Positive control. Fit one eighth on all four tagged legs
        # and both additional ordinary payments using the original books.
        dates = {}
        for u, v, offset in ((F, P, 0), (R, F, 16)):
            i = 0
            for j, d in enumerate(w[u]):
                if d == -v:
                    i += 1
                    dates[u, j] = 32 * i + offset
        for e, t in TRAIN["anchors"](ev, 1).items():
            assert dates.setdefault(e, 4 * t) == 4 * t
        for e, z in [
            ((R, 51), 17),
            ((F, 52), 21),
            ((F, 53), 22),
            ((B, 53), 26),
            ((B, 54), 27),
            ((F, 55), 31),
        ]:
            dates[e] = 32 * 9 + z
        assert (
            check["assign"](order, pred, {e: (v, v) for e, v in dates.items()})
            is not None
        )
        assert all(
            dates[v] - dates[u] == 4
            for u, v in (
                ((F, 46), (R, 45)),
                ((R, 51), (F, 52)),
                ((F, 58), (R, 57)),
                ((R, 63), (F, 64)),
                ((F, 53), (B, 53)),
                ((B, 54), (F, 55)),
            )
        )
    return root(ds[F, B])


def readings():
    shots = load(SOURCE / "joint_calibration/books.json.gz")
    guides = load(SOURCE / "guide.json.gz")
    optics = load(SOURCE / "off_path.json.gz")
    main = {}
    for key, row in shots.items():
        label = key + "/2/0"
        path = J["surveyed_path"](guides[label], *key.split("/")[:2])
        cols = {u: J["survey_counts"](row["ruler"][f"{u}/96"]) for u in path}
        (door, t), _, _ = J["R"]["decode"](optics[label], label, False)
        assert path[-2] == door
        main[key] = (t, length(path, cols))
    routes, times = L["clock_readings"](load(SOURCE / "common_clock/clocks.json.gz"))
    copies = load(AP / "common.json.gz")
    closed = {}
    for key, path in routes.items():
        cols = {int(u): J["survey_counts"](s) for u, s in copies[key].items()}
        closed[key] = (times[key], length(path, cols))
    assert len(main) == 16 and len(closed) == 8
    return main, closed


def main():
    p, q = bound()
    arms, closed = readings()
    t0, (lo, hi) = arms["2/1/vacant"]
    t1, (a, b) = arms["4/1/vacant"]
    assert (t0, t1) == (23, 27)
    g0, g1 = (t1 - t0) / (b - lo), (t1 - t0) / (a - hi)
    assert 2 * g0 * p > 1
    print(
        "Two tagged legs at the frozen conversion", float(2 * g0 * p), float(2 * g1 * q)
    )
    # Closed-trip rounding. Keep rigorous inner/outer enclosures of
    # the permissible lower and upper endpoints.
    half = Q(1, 2)
    left = max((t - half) / y for t, (x, y) in closed.values())
    lower = max((t - half) / x for t, (x, y) in closed.values())
    upper = min((t + half) / y for t, (x, y) in closed.values())
    right = min((t + half) / x for t, (x, y) in closed.values())
    # The open-arm prediction is anchored by subtracting the short vacant
    # reading. It must hold over the whole outer interval of closed gains.
    for t, (x, y) in arms.values():
        for g in (left, right):
            assert t - half < t0 + g * (x - hi) <= t0 + g * (y - lo) < t + half
    capmin, capmax = 1 / (2 * q), 1 / (2 * p)
    assert left <= lower < Q(61, 100) < capmin <= capmax < g0 < g1 < upper <= right
    for z, v in ((left, lower), (upper, right), (capmin, capmax)):
        assert v - z < Q(1, 10**10)
    print(
        "Open interval before train",
        float(lower),
        float(upper),
        "new upper endpoint",
        float(capmin),
    )
    u, v = inner_loop()
    assert 2 * left * (p + u) > Q(1968274, 10**6)
    assert 1 / (2 * (p + u)) < Q(305789, 10**6)
    assert 1 - 2 * left * p < Q(14585, 10**6)
    print(
        "Additional pair priced with and without tags. Four-leg bound",
        float(2 * left * (p + u)),
        "ceiling",
        float(1 / (2 * (p + u))),
        "remaining phase budget",
        float(1 - 2 * left * p),
    )
    for key, (t, (x, y)) in closed.items():
        if (t - half) / x == lower:
            print("Binding lower calibration", key, t, float(x))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
