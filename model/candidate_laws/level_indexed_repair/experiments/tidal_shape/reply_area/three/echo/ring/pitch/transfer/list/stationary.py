"""Follow-up. Exact stationary test with independent Bernoulli grants and finite door arithmetic."""

from fractions import Fraction as F
from functools import cache
from gzip import decompress
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PITCH = HERE.parents[1]
READ = run_path(str(PITCH.parent / "read.py"))
PANEL = run_path(str(HERE / "panel.py"))
PORTS = READ["ports"](False)


@cache
def step(state, grant):
    # State just before the odd service. S spends three, paying P once.
    # No other worker carries surplus past its turn.
    h = list(state[:6])
    stock = [0, 1, state[6], 0, state[7] + grant, 0, state[8]]
    d = 0
    for i in (2, 4, 6, 1, 3, 5):
        assert stock[i] <= 3
        for _ in range(stock[i]):
            j = PORTS[i][h[i - 1]]
            h[i - 1] = (h[i - 1] + 1) % 3
            if j > 0:
                stock[j] += 1
            if j == 1:
                d += 1 if i == 2 else -1
        stock[i] = 0
    return (*h, stock[2], stock[4], stock[6]), d


def stationary(start, q):
    # Use the unperturbed 40-cycle as a uniformly weighted initialization.
    x = start
    for _ in range(64):
        x = step(x, 0)[0]
    w = {}
    for _ in range(40):
        w[x] = 1
        x = step(x, 0)[0]
    assert len(w) == 40 and x == next(iter(w))
    for _ in range(7):
        updated = {}
        for x, n in w.items():
            for g, p in enumerate((q - 1, 1)):
                z = step(x, g)[0]
                updated[z] = updated.get(z, 0) + p * n
        if updated == {x: q * n for x, n in w.items()}:
            break
        w = updated
    else:
        raise AssertionError("no stationary law")
    # Any list from this actual opening is within the same closed support by mark 65.
    support = {start}
    for _ in range(64):
        support = {step(s, g)[0] for s in support for g in (0, 1)}
    assert support <= w.keys()
    return w


def finite(start, q, length):
    """Exact means on the same fixed opening and window, over all iid grant lists."""
    pi = {start: 1}

    def push(weights):
        next_pi = {}
        for s, mass in weights.items():
            for g, n in enumerate((q - 1, 1)):
                z = step(s, g)[0]
                next_pi[z] = next_pi.get(z, 0) + mass * n
        return next_pi

    for _ in range(64):
        pi = push(pi)
    # Average the distribution before the first edge over allowed start marks.
    by_lag = {}
    total = {}
    for j in range(64, length - 2):
        for s, m in pi.items():
            total[s] = total.get(s, 0) * q + m
        assert total.keys() == pi.keys()
        if length - 2 - j in (80, 40, 1):
            by_lag[length - 2 - j] = total.copy()
        pi = push(pi)
    for lag in (1, 40, 80):
        w = by_lag[lag]
        assert sum(w.values()) == (length - 65 - lag) * q ** (length - lag - 2)
        d = {s: step(s, 0)[1] for s in w}
        edges = {s: [(step(s, g)[0], n) for g, n in enumerate((q - 1, 1))] for s in w}

        def outcome(s, z):
            y = d[s] + d[z]
            return y, int(y == 0), int(y == -1)

        last = {
            s: tuple(sum(n * outcome(s, z)[i] for z, n in edges[s]) for i in range(3))
            for s in w
        }
        for _ in range(lag - 1):
            last = {
                s: tuple(sum(n * last[z][i] for z, n in edges[s]) for i in range(3))
                for s in w
            }
        a = c = 0
        for s in w:
            for z, n in edges[s]:
                y, b, m = outcome(s, z)
                y2, b2, m2 = last[z]
                a += n * w[s] * (b * m2 - m * b2)
                c += n * w[s] * y * y2
        denom = sum(w.values()) * q ** (lag + 1)
        assert a != 0
        if lag == 80:
            assert c > 0 if q == 2 else c < 0
        if lag == 40 and q == 2:
            assert c < 0
        print(
            f"finite N={length} lag={lag} C={float(F(c,denom)):+.7f} A={float(F(a,denom)):+.7f}"
        )


def products(w, q, maxlag):
    idx = {s: i for i, s in enumerate(w)}
    pairs = [(idx[step(s, 0)[0]], idx[step(s, 1)[0]]) for s in w]
    d = [step(s, 0)[1] for s in w]
    assert d == [step(s, 1)[1] for s in w]
    # Follow-up test of reflection for a particular pair of Y readings.
    # Start weights follow one edge with a specified Y, end scores average
    # the last edge with the specified Y. The intervening edges are free.
    start = [[0] * len(w) for _ in range(2)]
    end = [[0] * len(w) for _ in range(2)]
    for i, (n, pair) in enumerate(zip(w.values(), pairs, strict=True)):
        for j, prob in zip(pair, (q - 1, 1), strict=True):
            y = d[i] + d[j]
            if y in (0, -1):
                start[-y][j] += prob * n
                end[-y][i] += prob
    for lag in range(1, 81):
        if lag in (1, 80):
            a = sum(
                u * v - x * y
                for u, v, x, y in zip(start[0], end[1], start[1], end[0], strict=True)
            )
            if lag == 80:
                assert a != 0
            print(f"A{lag}={float(F(a,sum(w.values())*q**(lag+1))):+.8f}", end=" ")
        end = [[(q - 1) * arr[j] + arr[k] for j, k in pairs] for arr in end]
    weights = [n * x for n, x in zip(w.values(), d, strict=True)]
    assert sum(weights) == 0
    # r[j] / (sum(w) q^j) is E[D_0 D_j]. Average over future grants only.
    r = []
    for _ in range(maxlag + 2):
        r.append(sum(a * b for a, b in zip(weights, d, strict=True)))
        d = [(q - 1) * d[a] + d[b] for a, b in pairs]
    # Return numerator of E[Y_0 Y_j] over sum(w) q^(j+1).
    return [
        2 * q * r[j] + (q * q * r[j - 1] if j else r[j + 1]) + r[j + 1]
        for j in range(maxlag + 1)
    ]


def leading(matrix):
    """Exact sign of successive leading determinants by fraction-free elimination."""
    a = matrix
    last = 1
    for i in range(len(a)):
        v = a[i][i]
        if v <= 0:
            assert v < 0
            return i + 1
        for j in range(i + 1, len(a)):
            for k in range(j, len(a)):
                a[j][k], rem = divmod(a[j][k] * v - a[i][j] * a[i][k], last)
                assert not rem
        last = v
    return None


def hankel(c, size, shift):
    return leading([[c[i + j + shift] for i in range(size)] for j in range(size)])


def main():
    row = next(
        r
        for r in json.loads(decompress((PITCH / "free.json.gz").read_bytes()))
        if r["level"] == 202
        and r["seed"] == 1486
        and not r["priority"]
        and len(r["sites"]) == 7
    )
    _, offsets = READ["normalize"](row)
    seen = set()
    exclusions = []
    for i, hand in enumerate(PANEL["openings"](row, READ)):
        start = tuple(
            (v - u) % 3 for v, u in zip(hand[1:], offsets[1:], strict=True)
        ) + (0, 0, 0)
        for q in (2, 4):
            print("opening", i, "q", q)
            finite(start, q, 1100)
            if i == 0:
                finite(start, q, 4400)
            w = stationary(start, q)
            r = products(w, q, 80 * 29 if q == 2 else 80)

            def mean(j):
                return F(r[j], sum(w.values()) * q ** (j + 1))

            print(i, q, len(w), *(f"{float(mean(j)):+.7f}" for j in (40, 80)), end=" ")
            if q == 4:
                assert r[80] < 0
                print()
                continue
            assert seen.isdisjoint(w)
            seen.update(w)
            assert r[40] < 0 < r[80]
            # Positive row and column rescaling removes all denominators.
            c = r[::80]
            diff = [(q**80) * a - b for a, b in zip(c, c[1:])]
            assert hankel(c, 3, 0) is None and hankel(c, 2, 1) is None
            assert hankel(diff, 2, 0) is None
            assert hankel(diff, 2, 1) is None
            rates = [float(mean(j)) for j in range(0, 321, 80)]
            print(*(f"{v:+.8f}" for v in rates), end=" ")
            bad = []
            for shift in (0, 1):
                dim = hankel(c, 15, shift)
                if dim:
                    bad.append((2 * dim - 2 + shift, "HK"[shift], dim))
            exclusions.append(min(bad))
            print(exclusions[-1], flush=True)
    assert len(seen) == 709
    assert [lag for lag, _, _ in exclusions] == [23, 25, 29, 27, 29, 25, 25, 18]
    return exclusions


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
