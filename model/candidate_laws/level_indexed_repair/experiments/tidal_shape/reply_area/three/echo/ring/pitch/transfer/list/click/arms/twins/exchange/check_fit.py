"""Check the joint fit against the original records and two new panels."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
forecast = run_path(str(HERE / "fit.py"))["forecast"]


def test(row, order, flight=1):
    p, s, a, c, n, bits, log, raw, r19, r40, bills = row
    words, reports, paid, prices, received, sent = forecast(
        *row[:6], order(s, a, c, n, bits), flight
    )
    if flight != 1:
        return words != raw or reports[0] != r19[0] or reports[7] != r40[0]
    assert words == raw
    assert sorted(log) == sorted(paid)
    assert reports[0] == r19[0] and reports[7] == r40[0]
    for where, word, rc in bills:
        assert prices[where] == len(bytes.fromhex(word)) and rc == 8
    return received, sent


def check(rows, orders, sample):
    misses = 0
    count = reports = bills = 0
    for row in rows:
        received, sent = test(row, orders)
        p, s, a, c, n, bits, log, raw, u, v, prices = row
        count += sum(len(w) // 2 for w in raw)
        reports += len(u[0]) + len(v[0])
        bills += len(prices)
        misses += test(row, orders, flight=3)
        if not bits:
            continue
        g = sample(bytes.fromhex(raw[5]), 10, 54 + 3 * s, check_rates=True)
        for i, bit in enumerate(bits):
            k = 42 + 2 * s + 2 * n * i
            h = 82 + 4 * s + (4 * n - 1) * i
            z = int(bit) * (3 - g) // 2
            j = h - 4 + z
            m = (
                6 * s
                + (6 * n - 1) * i
                + ((120, 121, 120, 119), (118, 121, 118, 118))[p][g - 1 + int(bit)]
            )
            start = sent[7][3 * j - 1]
            via = received[4][m - 1]
            finish = received[0][k - 1]
            assert (start, via, finish) == (4 * j - 2, 4 * j - 1, 4 * h - 1)
            assert finish - start == 17 - 4 * z
    assert misses == len(rows)
    print(
        len(rows),
        "settings",
        count,
        "entries",
        reports,
        "reports",
        bills,
        "stops",
        misses,
        "misses with triple flight",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    C = run_path(str(HERE / "three_clocks.py"))
    T = C["T"]
    check(
        T["records"]() + C["records"]() + T["records"](True),
        T["plan"],
        T["S"]["sample"],
    )
