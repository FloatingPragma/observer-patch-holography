"""Two incident directions calibrate a supported flight. Opening 1486."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

START = {
    (19, 8): 193,
    (8, 19): 97,
    (8, 21): 97,
    (21, 8): 49,
    (21, 38): 49,
    (38, 21): 49,
}


def recover(arms):
    # E_i = a_i + log(f_i) in units b=1. The log terms cancel.
    (a, f, m, n), (c, g, u, v) = arms
    assert f * u == g * m
    assert n != v
    factor = (a - c) / (n - v)
    assert factor > 0
    return n * factor, v * factor


def generated():
    # All positions are transverse to the pulse. At t with exp(t)=A the
    # optical clock Y=F/b at station i is S[i]*A. The chart increment is
    # the distance on these links. E and D are exponentials of waits.
    S = {19: Q(2), 8: Q(3), 21: Q(4), 38: Q(5)}
    E = {19: Q(2), 8: Q(3), 21: Q(4), 38: Q(3)}
    D = {19: Q(4), 8: Q(2), 21: Q(5), 38: Q(2)}
    length = {
        frozenset((19, 8)): Q(2),
        frozenset((21, 8)): Q(3),
        frozenset((38, 21)): Q(5),
    }
    result, ratio = {}, {}
    for i, j in START:
        step = length[frozenset((i, j))]

        def reg(A):
            return (S[i] * A + step) * D[j] / S[j]

        m = (reg(15) - reg(10)) / 5
        n = reg(10) - m * 10
        assert reg(20) == m * 20 + n
        result[i, j] = step, S[i] * E[j] / S[j], m, n
        issue = 10 * S[i]
        arrival = issue + step
        ratio[i, j] = arrival / issue
        assert (20 / Q(10) - 1) / (reg(20) / reg(10) - 1) == ratio[i, j]
        assert issue * (ratio[i, j] - 1) == step
        # Doubling the second registration factor changes the interval test.
        assert 1 / (2 * reg(20) / reg(10) - 1) != ratio[i, j]
    route = ((19, 8), (8, 19), (8, 21), (21, 8))
    total = sum(ratio[e] - 1 for e in route)
    span = length[frozenset((19, 8))] + length[frozenset((8, 21))]
    assert 3 * total <= 6 * span
    assert 3 * sum(10 * S[i] * (ratio[i, j]-1) for i, j in route) == 6 * span
    assert recover([result[19, 8], result[21, 8]]) == (2, 3)
    assert recover([result[8, 21], result[38, 21]]) == (3, 5)
    for i, j in ((19, 8), (8, 21), (21, 38)):
        step, _, m, n = result[i, j]
        back, _, u, v = result[j, i]
        assert S[i] * n / m == step
        assert m * u == D[i] * D[j]
        assert S[i] / m <= S[j] <= S[i] * u
        assert S[j] * v / u == back
    a, f, m, n = result[19, 8]
    assert recover([(a + Q(1, 3), f, m, n), result[21, 8]]) == (Q(4, 3), 2)
    assert S[19] * n / m == 2
    # A single station's pilot and identical affine fits in both directions.
    # Positive early waits by log(2)<1. The two extreme scales attain both bounds.
    for s in (Q(1, 2), Q(1), Q(2)):
        for i, j, step, factor in ((Q(1), s, Q(2), 2 * s), (s, Q(1), 2 * s, 2 / s)):
            assert factor >= 1 and 5 - step >= 1 and Q(1, 2) <= i / j <= 2
            for A in (10, 15, 20):
                assert (i * A + step) * factor / j == 2 * A + 4
    print("Exact synthetic trials. Distances 2, 3, 5. Changed wait gives 4/3 for 2.")
    print("One pilot alone: range endpoints 3/2 and 3 both attained.")


def archive(base):
    p = run_path(str(base / "packets.py"))
    totals = Counter()
    for name, digest in p["ARCHIVES"].items():
        data = decompress((p["EX"] / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == digest
        for row in json.loads(data):
            w = p["books"](row)
            k = 42 + 2 * row[1]
            z = row[8][0][k - 1] - k + 2
            m = 63 + 3 * row[1]
            # On 21 the marked receipt from 8 is followed by an issue to 38.
            credits = [i for i, v in enumerate(w[21]) if v > 0]
            at = credits[m - 1]
            assert w[21][at : at + 2] == (8, -38)
            assert w[21][: at + 2].count(-38) == 22 + row[1]
            for (i, j), start in START.items():
                count = w[i].count(-j)
                received = [
                    n for n, v in enumerate((h for h in w[j] if h > 0), 1) if v == i
                ]
                assert len(received) == count >= start + 2
                assert received[1] <= 11
                assert received[start - 1] > {19: k, 8: 200, 21: m, 38: m}[j]
                if i == 19:
                    assert start == 193 and count == 200
                if j == 19:
                    assert received[start - 1 : start + 2] == [97, 98, 99]
                if j == 38:
                    assert received[start - 1 : start + 2] == [144, 147, 150]
            totals[z] += 1
    assert totals == {0: 688, 1: 304}
    print(
        "Six links, five directed ordinals each in 992 settings. Mark counts",
        dict(totals),
    )


def chart(base):
    # A separate check of nominal windows. None of these dates are clock data.
    data = run_path(str(base / "collapse.py"))
    t, c, u, d, fit, ids = (data[key] for key in ("T", "C", "U", "D", "FIT", "IDS"))
    dates = {
        (19, 8): ((0, 4), (768, 772, 776)),
        (8, 19): ((10, 18), (758, 766, 774)),
        (8, 21): ((2, 14), (754, 762, 770)),
        (21, 8): ((12, 28), (756, 772, 788)),
        (21, 38): ((4, 20), (748, 764, 780)),
        (38, 21): ((10, 26), (754, 770, 786)),
    }
    counts = Counter()
    for panel, orders, move in (
        (t["records"](), t["plan"], 0),
        (c["records"](), t["plan"], 0),
        (u["records"](t), u["H"]["orders"], 0),
        (d["records"](), d["orders"], 8),
    ):
        for row in panel:
            raw, _, _, _, recv, sent = fit["forecast"](*row[:6], orders(*row[1:6]))
            assert raw == row[7]
            mark = recv[0][41 + 2 * row[1]]
            for (origin, end), late in START.items():
                i, j = ids.index(origin), ids.index(end)
                doors = [fit["NEAR"][i][b] for b in bytes.fromhex(raw[i]) if b < 3]
                slots = fit["P"]["slots"](row[0])[end]
                payers = [slots[b - 3] for b in bytes.fromhex(raw[j]) if b >= 3]
                a = [s for s, v in zip(sent[i], doors, strict=True) if v == end]
                b = [s for s, v in zip(recv[j], payers, strict=True) if v == origin]
                assert b == [v + 1 for v in a]
                early, tail = dates[origin, end]
                assert tuple(a[:2]) == early
                shift = move if origin != 19 else 0
                assert tuple(a[late - 1 : late + 2]) == tuple(h + shift for h in tail)
                assert b[1] < mark - 1 and a[late - 1] >= mark + 157
            counts[move] += 1
    assert counts == {0: 704, 8: 288}
    print("Nominal windows replayed on all settings.")


def check():
    generated()
    archive(Path(__file__).resolve().parent)


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chart", action="store_true")
    parser.add_argument(
        "--directory", type=Path, default=Path(__file__).resolve().parent
    )
    args = parser.parse_args()
    generated()
    archive(args.directory)
    if args.chart:
        chart(args.directory)
