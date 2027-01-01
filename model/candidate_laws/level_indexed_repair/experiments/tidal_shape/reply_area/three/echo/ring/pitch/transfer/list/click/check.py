"""A local click at 8. The reader uses no payment list, prior doors or remote book."""

from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from math import comb, sqrt
from pathlib import Path
from runpy import run_path


OPEN = (26, 0, 18, 3, 10, 21, 14, 25)
HIT = (19, 16, 12, 17, 20, 13, 10, 15)
LAGS = (4, 40, 80, 160, 240, 320)


def clicks(book, row, length):
    """8's signed book indexed by sponsor receipt, from mark 1 onward."""
    assert row["sites"][1] == 8
    sponsor = 3 + row["incoming"][1].index(19)
    back = 3 + row["incoming"][1].index(3)
    first = row["doors"][1].index(3)
    raw = bytes.fromhex(book) if isinstance(book, str) else book
    blocks = iter(groupby(raw, lambda v: v >= 3))
    bits = bytearray()
    for _ in range(length):
        inc, items = next(blocks)
        intake = tuple(items)
        assert inc and intake.count(sponsor) == 1 and len(set(intake)) == len(intake)
        out, items = next(blocks)
        paid = tuple(items)
        assert not out and len(paid) == len(intake)
        bits.append(back in intake and paid[0] == first)
    assert next(blocks, None) is None
    return bytes(bits)


def forecast(tickets, opening=0):
    """Laboratory prediction. Output spans marks 66 through len(tickets)."""
    phase = OPEN[opening]
    bits = bytearray()
    for i, grant in enumerate(tickets[:-1], 2):
        phase = (phase + 29 + grant) % 40
        if i >= 66:
            bits.append(grant == 1 and phase == HIT[opening])
    return bytes(bits)


@cache
def return_chance(n, q):
    """Conditional click probability n marks after a click, grant chance 1/q."""
    assert n >= 1 and q in (2, 4)
    return F(
        sum(
            comb(n - 1, k - 1) * (q - 1) ** (n - k)
            for k in range(1 + (-29 * n - 1) % 40, n + 1, 40)
        ),
        q**n,
    )


def account(s, h, modulus, ports):
    chips = sum(h[i] * s[j] for i, j in ((2, 6), (4, 7), (6, 8)))
    turns = sum(h[i] - h[k] for i in range(1, 7) for k in ports[i][: s[i - 1]])
    return (chips + turns) % modulus


def certificate(folder):
    """Check every reachable edge from any of 729 normalized openings."""
    ev = run_path(str(folder / "stationary.py"))
    step, ports = ev["step"], ev["PORTS"]
    # Zero at the sponsor (index 0) and the collector (index -1).
    h = tuple((29 * j) % 40 for j in (0, 1, 4, 11, 29, 36, 39, 0))
    a = (0, 0, 1, 3, 0, -3, -1, 0)
    for i in range(1, 7):
        for weights, m in ((h, 40), (a, 8)):
            assert (3 * weights[i] - sum(weights[k] for k in ports[i])) % m == 0

    @cache
    def coordinates(s):
        label = account(s, a, 8, ports)
        return account(s, h, 40, ports), (2, 0, 1, 5, 7, 6, 4, 3).index(label)

    def detector(s):
        # The right relay (index 6) clears whatever was pending at it.
        incoming = any(ports[6][(s[5] + j) % 3] == 1 for j in range(s[8]))
        return incoming and ports[1][s[0]] == 6

    setup = run_path(str(folder / "check.py"))["setup"]
    for prior in (False, True):
        row = setup(prior)
        _, off = ev["READ"]["normalize"](row)
        for i, hand in enumerate(ev["PANEL"]["openings"](row, ev["READ"])):
            s = tuple((k - j) % 3 for k, j in zip(hand[1:], off[1:], strict=True)) + (
                0,
                0,
                0,
            )
            assert coordinates(s) == (OPEN[i], i)

    states = {s + (0, 0, 0) for s in product(range(3), repeat=6)}
    for turn in range(13):
        nxt = set()
        errors = 0
        for s in states:
            p, i = coordinates(s)
            for g in (0, 1):
                z = step(s, g)[0]
                nxt.add(z)
                u, j = coordinates(z)
                assert j == i and u == (p + 29 + g) % 40
                errors += detector(z) != (g == 1 and u == HIT[j])
        assert errors == (15 if turn == 0 else 0)
        if turn == 12:
            assert states == nxt and len(states) == 709
        states = nxt
    print(
        "All 729 openings, both grant choices. 15 errors at mark 2, none from mark 3 onward."
    )


def leading(rows):
    """Return successive leading determinant signs. Exact integer elimination."""
    previous = 1
    for i, row in enumerate(rows):
        pivot = row[i]
        yield (pivot > 0) - (pivot < 0)
        if not pivot:
            return
        for j in range(i + 1, len(rows)):
            r = rows[j]
            for k in range(i + 1, len(rows)):
                r[k], rem = divmod(pivot * r[k] - r[i] * row[k], previous)
                assert not rem
        previous = pivot


def moments():
    # Scale E[X_0 X_{80j}] by 80 * 2^(80j).
    v = [1] + [0] * 39
    c = [1]
    for n in range(1, 41 * 80 + 1):
        v = [v[k] + v[k - 1] for k in range(40)]
        if n % 80 == 0:
            assert v[0] % 2 == 0 and v[0] // 2 == return_chance(n, 2) * 2**n
            c.append(v[0] // 2)
    for shift, expected in ((0, [1] * 21), (1, [1] * 20 + [0])):
        mat = [[c[i + j + shift] for i in range(21)] for j in range(21)]
        assert list(leading(mat)) == expected
    assert return_chance(40, 2) == F(1, 2**40)
    assert return_chance(80, 2) > return_chance(160, 2) > F(1, 80)
    assert return_chance(80, 4) < F(1, 160) < return_chance(160, 4)
    print("Positive 21 by 21 Hankel matrix, singular first shift.")


def totals(bits):
    # bits[0] corresponds to mark 66, every gap uses the same starts.
    starts = [i for i, b in enumerate(bits[: -max(LAGS)]) if b]
    return [len(starts)] + [sum(bits[i + n] for i in starts) for n in LAGS]


def report(rows):
    n = len(rows)
    m, *hits = map(sum, zip(*rows, strict=True))
    rates = [v / m for v in hits]
    # Cluster standard errors for pooled ratios. Treat a whole list as a unit.
    errors = [
        sqrt(n * sum((r[i + 1] - x * r[0]) ** 2 for r in rows) / (n - 1)) / m
        for i, x in enumerate(rates)
    ]
    return m, hits, rates, errors


def books(folder):
    parent = run_path(str(folder / "check.py"))
    panel = parent["PANEL"]
    body = decompress((folder / "records.json.gz").read_bytes())
    assert (
        sha256(body).hexdigest()
        == "247f3a932d2b8516baa99a4dde27dc39628ecd98d02023a3fedb2493a5ea315d"
    )
    cases = list(panel["cases"]())
    data = json.loads(body)
    assert len(data) == 2 * len(cases)
    summaries = {}
    checks = 0
    for j, case in enumerate(cases):
        name, i, q = case
        count, length, _ = panel["SIZES"][name]
        ordinary = None
        for priority in (False, True):
            row = parent["setup"](priority)
            entry = data[j + priority * len(cases)]
            assert (entry["panel"], entry["opening"], entry["q"]) == case
            assert entry["priority"] == priority and len(entry["books"]) == count
            read = [clicks(book, row, length)[65:] for book in entry["books"]]
            for k, bits in enumerate(read):
                assert bits == forecast(panel["tickets"](*case, k), i)
                checks += len(bits)
            if priority:
                assert ordinary == read
            else:
                ordinary = read
        summaries.setdefault((name, q), []).extend(totals(bits) for bits in ordinary)
    assert checks == 2 * (844800 - 65 * 384)
    for (name, q), rows in summaries.items():
        m, hits, rates, errors = report(rows)
        print(name, q, len(rows), m, hits)
        for gap, rate, err in zip(LAGS, rates, errors, strict=True):
            print(gap, f"{float(return_chance(gap, q)):.7f} {rate:.7f} ({err:.7f})")
    print(checks, "click and no-click readings including the two priority settings")
    return summaries


def main(folder):
    certificate(folder)
    moments()
    books(folder)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(Path(__file__).resolve().parents[1])
