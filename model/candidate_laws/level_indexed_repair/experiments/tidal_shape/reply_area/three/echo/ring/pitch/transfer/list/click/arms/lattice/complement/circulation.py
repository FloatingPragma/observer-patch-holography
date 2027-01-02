"""Predict the fourth test bill and check reflection of squared circulation."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "grant_pair.py"))
D, R = A["D"], A["F"]
assert A["IDS"] == (8, 21, 38, 23, 10, 3)
TOTAL = (2,) * 3 + (1,) * 6 + (2,) * 3 + (1,) * 6


def current(bill):
    """One for a payment to the next worker, minus one to the previous."""
    return sum(
        n * {"L": -1, "R": 1, "O": 0}[R["direction"](k // 3, k % 3)]
        for k, n in enumerate(bill)
    )


def phases(w):
    return [w[j:] + w[:j] for j in range(4)]


def squares(w):
    return tuple(x * x for x in w)


def four():
    # Work from the 320 allowed last directions, independent of the measured bills.
    cases = R["forecast"]()
    successor = {}
    for s, b in cases.items():
        starts = [
            next(d for d in range(3) if R["direction"](j, d) == c)
            for j, c in enumerate(s)
        ]
        successor[s] = "".join(
            R["direction"](j, (d + n) % 3)
            for j, (d, n) in enumerate(zip(starts, D["counts"](b), strict=True))
        )
    assert len(cases) == 320 and set(successor.values()) == set(cases)
    for s in successor:
        x = s
        sum_counts = Counter()
        for i in range(4):
            sum_counts.update(dict(enumerate(cases[x])))
            x = successor[x]
            assert (x == s) == (i == 3)
        assert tuple(sum_counts[j] for j in range(18)) == TOTAL
    return cases, successor


def read():
    cases, successor = four()
    early = D["records"]()
    data = decompress((HERE / "after_grant.json.gz").read_bytes())
    assert sha256(data).hexdigest() == A["SHA"]
    late = json.loads(data)
    batches = {}
    for pace in (59, 83):
        buf = decompress((HERE / f"shift{pace}.json.gz").read_bytes())
        assert sha256(buf).hexdigest() == R["G"]["DIGEST"][pace]
        batches[pace] = iter(json.loads(buf))
    panels = {}
    for (m, p, plan, before), (n, q, ops, after) in zip(early, late, strict=True):
        priority, opening, log, r, _ = next(batches[m])
        assert (m, p, plan) == (n, q, ops) == (m, priority, opening)
        assert len(before) == len(after) == 4
        one = []
        control = []
        s = []
        words = tuple(map(bytes.fromhex, r))
        for j, (origin, later) in enumerate(zip(before, after, strict=True)):
            if j == 3:
                expected = tuple(
                    t - sum(v) for t, v in zip(TOTAL, zip(*one), strict=True)
                )
                prediction = -sum(map(current, one))
            h, (b,) = A["read"](words, log, plan, p, origin, j + 24, 0)
            other, (_, restored) = A["read"](
                words, log, plan, p, later[:2], j + 24 + m, m
            )
            missing = D["bill"](later[2], p)
            assert b == restored
            assert b == cases[A["directions"](h)]
            assert missing == cases[A["directions"](other)]
            if j == 3:
                assert b == expected and current(b) == prediction
            s.append(A["directions"](h))
            one.append(b)
            control.append(missing)
        assert [successor[x] for x in s] == s[1:] + s[:1]
        panel = panels.setdefault((m, p), {})
        assert tuple(plan) not in panel
        panel[tuple(plan)] = (
            tuple(map(current, one)),
            tuple(map(current, control)),
            tuple(s),
        )
    assert all(next(batch, None) is None for batch in batches.values())
    ref = panels[59, False]
    assert (
        len(panels) == 4 and len(ref) == 80 and all(p == ref for p in panels.values())
    )
    assert Counter(v for _, _, block in ref.values() for v in block) == Counter(
        cases.keys()
    )
    return ref


def test(panel):
    # Hold the fourth cut out of a fixed-origin covariance. Keep the same
    # first reading when comparing the later preparation without restoration.
    def covariance(pairs):
        x, y = zip(*pairs, strict=True)
        n = len(x)
        return F(sum(a * b for a, b in pairs), n) - F(sum(x) * sum(y), n * n)

    predicted = [(x[0] ** 2, sum(x[:3]) ** 2) for x, _, _ in panel.values()]
    measured = [(x[0] ** 2, x[3] ** 2) for x, _, _ in panel.values()]
    omitted = [(x[0] ** 2, y[3] ** 2) for x, y, _ in panel.values()]
    assert covariance(predicted) == covariance(measured) == F(8311, 1280)
    assert covariance(omitted) == F(6797, 6400)
    signed = [row for x, _, _ in panel.values() for row in phases(x)]
    control = [row for _, y, _ in panel.values() for row in phases(y)]
    assert Counter(control) == Counter(signed)
    assert Counter(signed) == Counter(tuple(-z for z in row[::-1]) for row in signed)
    q = [squares(row) for row in signed]
    assert len(q) == 320 and len(set(q)) == 59
    assert (
        Counter(q)
        == Counter(row[::-1] for row in q)
        == Counter(row[1:] + row[:1] for row in q)
    )
    # At fixed cut 24 the mean differs from that at the other three cuts.
    assert tuple(map(sum, zip(*(squares(x) for x, _, _ in panel.values())))) == (
        261,
        165,
        265,
        185,
    )
    miss = sum((a[-1] ** 2 != b[-1] ** 2) for a, b, _ in panel.values())
    assert miss == 78
    print(
        "Cuts 24 to 27. Fourth squares that change without the restoring unit",
        miss,
        "of",
        len(panel),
    )
    # Keep the same opening and cut while changing only the restoring operation.
    assert sum(a[0] != b[0] for a, b in zip(signed, control, strict=True)) == 291
    assert (
        sum(a[0] ** 2 != b[0] ** 2 for a, b in zip(signed, control, strict=True)) == 276
    )
    assert panel[()][:2] == ((2, -1, -1, 0), (1, 1, 2, -4))
    pair = Counter(row[:2] for row in q)
    assert [pair[key] for key in ((0, 0), (0, 9), (9, 0), (9, 9))] == [36, 8, 8, 0]
    mu = F(sum(row[0] for row in q), 320)
    c = [F(sum(row[0] * row[i] for row in q), 320) - mu**2 for i in range(4)]
    assert mu == F(219, 80)
    assert c == [F(n, 6400) for n in (122679, 7519, 16039, 7519)]
    # Reflected contrast across the central gap, invariant under centering.
    gap = F(sum((b - a) * (c - d) for a, b, c, d in q), 320)
    assert gap == c[1] - 2 * c[2] + c[3] == -F(213, 80)
    w0 = (c[0] + 2 * c[1] + c[2]) / 4
    wh = (c[0] - c[2]) / 2
    wp = (c[0] - 2 * c[1] + c[2]) / 4
    assert (w0, wh, wp) == (F(38439, 6400), F(1333, 160), F(773, 160))
    for i, wave in enumerate((1, 0, -1, 0)):
        assert c[i] == w0 + wh * wave + wp * (-1) ** i
    print(
        "Mean", mu, "lag numerators over 6400", [int(v * 6400) for v in c], "gap", gap
    )
    print("Discrete weights", w0, wh, wp)
    return c


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    test(read())
