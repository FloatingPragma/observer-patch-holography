"""Early link identities on 1486 and a finite free-echo prediction on the plane."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def links():
    data = run_path(str(Path(__file__).with_name("collapse.py")))
    t, c, u, d, fit, ids = (data[key] for key in ("T", "C", "U", "D", "FIT", "IDS"))
    totals = Counter()
    for rows, plan in (
        (t["records"](), t["plan"]),
        (c["records"](), t["plan"]),
        (u["records"](t), u["H"]["orders"]),
        (d["records"](), d["orders"]),
    ):
        for row in rows:
            raw, _, _, _, recv, sent = fit["forecast"](*row[:6], plan(*row[1:6]))
            assert raw == row[7]
            earlier = recv[0][41 + 2 * row[1]]
            for origin, end in ((19, 8), (8, 19), (8, 21), (21, 8), (21, 38), (38, 21)):
                i, j = ids.index(origin), ids.index(end)
                doors = [fit["NEAR"][i][b] for b in bytes.fromhex(raw[i]) if b < 3]
                slots = fit["P"]["slots"](row[0])[end]
                payers = [slots[b - 3] for b in bytes.fromhex(raw[j]) if b >= 3]
                a = [s for s, v in zip(sent[i], doors, strict=True) if v == end][:2]
                b = [s for s, v in zip(recv[j], payers, strict=True) if v == origin][:2]
                assert len(a) == 2 and b == [s + 1 for s in a]
                assert 0 <= a[0] < b[0] < a[1] < b[1] < earlier - 1
                totals[origin, end, tuple(a)] += 1
    assert totals == {
        (19, 8, (0, 4)): 992,
        (8, 19, (10, 18)): 992,
        (8, 21, (2, 14)): 992,
        (21, 8, (12, 28)): 992,
        (21, 38, (4, 20)): 992,
        (38, 21, (10, 26)): 992,
    }
    return totals


def ray(w1, w2, b, length):
    # On the increasing linear tail, u=constant-1/(b^2 W), v=W+constant.
    assert w1 < w2 < 0
    du = (1 / w1 - 1 / w2) / (b * b)
    assert du * (w2 - w1) == length**2


def echo_checks():
    checks = 0
    for b in (Q(1, 10), Q(1), Q(3, 2), Q(7, 3)):
        for i in range(1, 17):
            root = Q(i, 17)
            x = 1 / root - root
            length = x / b
            r = root**2
            ratio = r**2
            assert (1 - r) ** 2 == x**2 * r and 0 < ratio < 1
            gamma = 1 + x * x / 2
            assert gamma == (r + 1 / r) / 2
            # Moving a transverse interval scale leaves the same dimensionless result.
            for scale in (Q(1, 2), Q(1), Q(11, 7)):
                assert (b / scale) * (length * scale) == x
            sends = [-Q(8), -Q(7), -Q(6)]
            for wait in (Q(0), r / 2):
                received = []
                for s in sends:
                    hit = r * s
                    back = r * (hit + wait)
                    ray(s, hit, b, length)
                    ray(hit + wait, back, b, length)
                    received.append(back)
                assert received[2] - received[1] == received[1] - received[0] == ratio
                assert -1 / received[-1] > 1 / (8 * ratio)
                checks += 1
            # Vary the turnaround at the last reflection.
            assert r * (r * sends[2] + r / 3) - ratio * sends[1] != ratio
            # Equal supported proper intervals give geometric F values.
            # The two return frequency ratios differ even with perfect clocks.
            f = (Q(1), Q(2), Q(4))
            y = [a + 2 * x for a in f]
            assert 1 < y[1] / y[0] < y[2] / y[1] < 2
    assert checks == 128
    return checks


def source_checks():
    # Independent exact slab family F=1+a*u^n until u=1, then linear.
    # In wave coordinates the supported integral has density 2F''.
    for n in range(2, 9):
        for a in (Q(1, 13), Q(2, 3), Q(5)):
            b = n * a
            edges = [Q(j * j, 25) for j in range(6)]
            bins = [
                2 * n * a * (v ** (n - 1) - u ** (n - 1))
                for u, v in zip(edges, edges[1:])
            ]
            assert sum(bins) == 2 * b
    # The three small-ball errors telescope, with independent readout error.
    for eta in (Q(2), Q(3, 7)):
        coupling = Q(11, 5)  # only the product with eta enters the identity
        scale = Q(3, 5)
        for error in range(-5, 6):
            s, area, t, g = Q(error, 7), Q(-2, 3), Q(4), Q(9, 2)
            eb = s - eta * coupling * scale * t
            ea = area + scale * g
            es = s + eta * area
            assert eb + eta * ea - es == eta * scale * (g - coupling * t)
            read = t + Q(error, 11)
            bound = (abs(eb) + eta * abs(ea) + abs(es)) / (eta * scale)
            assert abs(g - coupling * read) <= bound + coupling * abs(read - t)


def check():
    source_checks()
    return links(), echo_checks()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    contacts, controls = check()
    print("First two send dates in the nominal fit", dict(contacts))
    print("Exact free returns including fixed turnaround", controls)
