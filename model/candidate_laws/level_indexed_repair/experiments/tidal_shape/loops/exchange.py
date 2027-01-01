"""Exact timing limits for the projected two-direction record at 27 and 12."""

from fractions import Fraction as Q
from gzip import decompress
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source.py"))
A, B, C = (S[k] for k in ("A", "B", "C"))


def read(row, kind):
    """Retain peer payment ordinals and receipt counts, with no simulator dates."""
    roster = {int(u): v for u, v in row["roster"].items()}
    trial = row[kind]
    opening = {u: row["start"][u][2:] for u in trial["words"]}
    funds = {int(u): v for u, v in trial["grants"].items()}
    books = S["settle"](roster, row["sink"], dict(trial, opening=opening), funds)
    local = {}
    for u, v in ((27, 12), (12, 27)):
        n = row["start"][str(u)][0]
        issued, received = [], []
        for credit, peer in S["answer"](u, books[u], roster):
            n += credit
            if peer == v:
                (received if credit else issued).append(n)
        local[u] = issued, received
    f = list(zip(local[27][0], local[12][1], strict=True))
    r = list(zip(local[27][1], local[12][0], strict=True))
    return f, r


def limits(f, r):
    """L and U of the proof, including the pairs attaining them."""
    lo, hi = [], []
    for i, (x, y) in enumerate(f, 1):
        for j, (a, b) in enumerate(r, 1):
            if a <= x and b >= y:
                return None
            if b > y:
                lo.append((Q(b - y, a - x), i, j))
            if a < x:
                hi.append((Q(y - b, x - a), i, j))
    return max(lo), min(hi)


def envelope(f, r, s, lower, upper):
    """Certificate with uniform X spacing s. Construct Y from its lower bounds."""

    def least(t):
        return max(s * x + min(lower * (t - y), upper * (t - y)) for x, y in f)

    margin = min(s * a - least(b) for a, b in r)
    assert margin > 0
    ys = [y for _, y in f + r]
    return {t: least(t) + margin / 2 for t in range(min(ys), max(ys) + 1)}


def certify(f, r, L, U):
    """Check an exact strict realization within 1/1000 of the critical product."""
    lower = L + Q(1, 100000)
    upper = U - Q(1, 100000)
    assert L / U < lower / upper < L / U + Q(1, 1000)
    # Endpoints of the interval of possible minimum X spacings.
    ys = envelope(f, r, lower, Q(1), lower / upper)
    xs = envelope([(b, a) for a, b in r], [(y, x) for x, y in f], Q(1), upper, lower)
    for t in (Q(0), Q(1, 2), Q(1)):
        X = {i: (1 - t) * x + t * lower * i for i, x in xs.items()}
        Y = {i: (1 - t) * i + t * y for i, y in ys.items()}
        assert all(X[x] < Y[y] for x, y in f)
        assert all(Y[b] < X[a] for a, b in r)
        dx = [b - a for a, b in pairwise(X.values())]
        dy = [b - a for a, b in pairwise(Y.values())]
        assert min(dx) > 0 and min(dy) > 0
        assert max(dx) * max(dy) <= lower / upper * min(dx) * min(dy)


def possibilities(f, masked):
    """Input contains exactly one missing return count. No access to the full record."""
    (i,) = [j for j, (a, _) in enumerate(masked) if a is None]
    result = {}
    for z in range(masked[i - 1][0] + 1, masked[i + 1][0]):
        r = masked[:i] + [(z, masked[i][1])] + masked[i + 1 :]
        bounds = limits(f, r)
        if bounds:
            (L, *_), (U, *_) = bounds
            certify(f, r, L, U)
            result[z] = L / U
    return result


def check():
    assert Q(12, 5) < Q(5, 4) ** 4 < Q(5, 2)
    rows = json.loads(decompress((HERE / "source.json.gz").read_bytes()))
    expected = {
        "two": ((2, Q(1, 2)), (2, Q(1, 2))),
        "inside": ((Q(14, 13), Q(5, 6)), (2, Q(2, 3))),
        "collar": ((Q(5, 4), Q(1, 2)), (2, Q(5, 6))),
    }
    for kind, pairs in expected.items():
        for arm in (A, B, C):
            f, r = read(rows[arm], kind)
            (L, i, j), (U, k, h) = limits(f, r)
            assert (L, U) == pairs[arm == B]
            certify(f, r, L, U)
            print(
                kind,
                arm,
                len(f),
                len(r),
                "product >",
                L / U,
                "at",
                f[i - 1],
                r[j - 1],
                f[k - 1],
                r[h - 1],
            )
            if kind == "collar":
                assert len(f) == len(r) == 37
                n = 27 if arm == B else 26
                masked = [
                    (None if pos == n else a, b) for pos, (a, b) in enumerate(r, 1)
                ]
                candidates = possibilities(f, masked)
                anchor = {A: 174, B: 177, C: 173}[arm]
                small = Q(8, 5) if arm == B else Q(3, 2)
                assert candidates == {
                    anchor: L / U,
                    anchor + 1: small,
                    anchor + 2: small,
                }
                assert [z for z, p in candidates.items() if p < 2] == [
                    anchor + 1,
                    anchor + 2,
                ]
                assert r[n - 1][0] == anchor
    print(
        "All nine sharp thresholds and three retrospective missing-return tests pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
