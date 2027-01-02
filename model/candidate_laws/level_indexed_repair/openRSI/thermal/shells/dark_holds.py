"""Binary answers and the two conditional dark holds. See DARK_HOLDS.md."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GROUP = (1, 2, 2, 4, 4, 6, 7)
Q = 1 << 22


def unpack(trial):
    (_, start, *laps), _ = trial
    assert start == [121, 122] and len(laps) == 104
    r = len(laps[0][1][1])
    assert all(tuple(map(len, marks)) == (198, r) for _, marks in laps)
    return r, [
        [0] + [v - start[1 - side] for _, marks in laps for v in marks[side]]
        for side in (0, 1)
    ]


def build(mark, p, q):
    dates = [p * i + q * m for i, m in enumerate(mark)]
    assert all(a < b for a, b in zip(dates, dates[1:]))
    bits = {dates[i]: int(mark[i] > mark[i - 1]) for i in range(2, len(mark))}
    return dates, bits


def conflict(bits, lag):
    return any(bits.get(t + lag, b) != b for t, b in bits.items())


def check(priority, p, q):
    k, s = divmod(p + q, p - q)
    assert not s
    other = 39 + 58 - k
    forced = set(range(1, 104))
    labels = {}
    for group, trial in zip(GROUP, priority, strict=True):
        r, (f, g) = unpack(trial)
        L = 198
        d = L - r
        assert d in (48, 51, 54)
        A, B = p * L + q * r, p * r + q * L
        assert A - B == (p - q) * d
        a, left = build(f, p, q)
        b, right = build(g, p, q)
        ta = [t * B for t in a]
        tb = [t * A for t in b]
        assert all(ta[i] > tb[j] for i, j in enumerate(f) if j > 0)
        assert all(tb[j] > ta[i] for j, i in enumerate(g) if i > 0)
        for h in range(1, 104):
            assert max(ta[h * L], tb[h * r]) < min(ta[h * L + 1], tb[h * r + 1])
        assert max(ta[-1], tb[-1]) < 104 * A * B
        # One stronger witness uses constant offsets in each station's units.
        # Terminal receipts then align for all 104 purchases.
        ta = [(t + 2 * q) * B for t in a]
        tb = [(t + 4 * q) * A for t in b]
        assert all(ta[i] > tb[j] for i, j in enumerate(f) if j > 0)
        assert all(tb[j] > ta[i] for j, i in enumerate(g) if i > 0)
        assert all(ta[h * L] == tb[h * r] == h * A * B for h in range(1, 105))
        assert labels.setdefault(group, (left, right)) == (left, right)
        m = other * (A - B)
        for M, P, w, y, bits, i, v in (
            (L, A, f, a, left, 75, 0),
            (r, B, g, b, right, 97 - d, 1),
        ):
            assert w[i + d] - w[i] == d
            assert (bits[y[i]], bits[y[i + d]]) == (v, 1 - v)
            assert y[i + d] - y[i] == k * (A - B)
            # Any tested lag spans less than a purchase. From receipt M
            # on, each pair can be moved back to the first three purchases.
            assert 103 * (A - B) < P
            assert all(
                y[j + M] - y[j] == P and bits[y[j + M]] == bits[y[j]]
                for j in range(M, len(y) - M)
            )
            early = {y[j]: bits[y[j]] for j in range(2, 3 * M + 1)}
            stride = (4 if M == 198 else 2) * p + 3 * q
            bound = (49 if r == 144 else 99) if M == 198 else 201 - r
            assert all(conflict(early, j * stride) for j in range(1, bound))
            forced = {n for n in forced if conflict(early, n * (A - B))}
            assert y[-1] + 2 * m < Q
            assert not conflict(bits, m) and not conflict(bits, 2 * m)
    assert forced == {k}
    # Distinct groups require orthogonal preparations for a common
    # unitary with a fixed binary detector per station.
    for x, z in combinations(labels.values(), 2):
        assert any(
            answer != v.get(t, answer)
            for u, v in zip(x, z, strict=True)
            for t, answer in u.items()
        )
    assert len(labels) == 5
    print(f"{p}:{q} unique forced hold {k}, control hold {other}, five preparations.")


def main(directory=HERE):
    s = run_path(str(directory / "seven.py"))
    data = s["S"]["T"]["READ"](directory / "seven.json.gz", s["DIGEST"])
    assert [key for key, *_ in data] == [
        [rev, 0, 0, 0, 113, 118] for rev in (False, True)
    ]
    assert all(
        unpack(a) == unpack(b) for a, b in zip(data[0][1:], data[1][1:], strict=True)
    )
    for key, *priority in data:
        print("Reverse priority", key[0])
        for p, q in ((20, 19), (59, 57)):
            check(priority, p, q)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
