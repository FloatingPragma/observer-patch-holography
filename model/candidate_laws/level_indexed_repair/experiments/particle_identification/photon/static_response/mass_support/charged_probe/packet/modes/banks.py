"""Which terminal counters can identify the same signed deposit on either outgoing route?"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
RING, load, panel = (LAB[name] for name in ("RING", "load", "panel"))
# Two independent far catchers per branch; orientation is fixed in the source chart.
EXTERIOR = (0, 1, 0, 1, 2, 2, -2, -2, -2, -2, 2, 2)


def admitted_unit_banks(response):
    # multiply by one common integer to do every comparison exactly
    denominator = lcm(*(q.denominator for row in response for q in row))
    rows = [[int(denominator * q) for q in row] for row in response]
    assert denominator == 770
    multiplicity = Counter(a + b for a, b in product((-1, 0, 1), repeat=2))
    admitted = Counter()
    configurations = 0
    for totals in product(multiplicity, repeat=6):
        ways = prod(multiplicity[t] for t in totals)
        configurations += ways
        # q = G * totals / 3; the return fraction at each forwarder is 1/3.
        x, y = (
            sum(n * t for n, t in zip(row, totals, strict=True)) for row in rows[1:3]
        )
        if x and x == y and 2 * x == 3 * denominator * totals[1]:
            assert len(set(totals)) == 1
            admitted[F(totals[1], 2)] += ways
    assert configurations == 3**12
    assert admitted == {F(1): 1, F(-1): 1, F(1, 2): 64, F(-1, 2): 64}
    return configurations, admitted


def main():
    static = load(LAB["STATIC"] / "books.json.gz")
    paths, response, _ = RING["read_records"](static, RING["MOUNTS"])
    data = load(HERE.parent / "books.json.gz")
    sites, chart, rows = data["sites"], data["chart"], data["rows"]
    assert sites == static["sites"]
    size, counts = admitted_unit_banks(response["far"])
    # Solve the harmonic equations using the pair means; check their ring,
    # forwarder, and terminal values independently against the signed receipts.
    means = [F(EXTERIOR[j] + EXTERIOR[j + 1], 2) for j in range(0, 12, 2)]
    gain, offset = LAB["calibration"](static, paths, means)
    for u, coefficient in zip(sites[12:], EXTERIOR, strict=True):
        gain[u] = coefficient
    for u in sites[6:12]:
        values = [0]
        for v in chart[str(u)][0]:
            values.append(values[-1] + gain[u] - gain[v])
        assert values.pop() == 0
        offset[u] = values
    signed = [F(1, 2), F(1, 2), F(1, 2), F(-1, 2), F(-1, 2), F(1, 2)]
    for j, u in enumerate(sites[:6]):
        shots = paths[f"far/{j}"]
        outcomes = [gain[sites[path[-1]]] for path in shots]
        assert (
            len(shots) == 770
            and sum(outcomes) == 770 * signed[j]
            and gain[u] == signed[j]
        )
    for i in (1, 3, 5):
        s, a, x, y = (sites[(i + k) % 6] for k in range(4))
        rim = sites[6 + (i + 2) % 6]
        for field in (-1, 0, 1, 2):
            quiet = panel(rows[f"{i}/{field}/bypass"]["quiet"], chart)
            row = rows[f"{i}/{field}/both"]
            path, trail = LAB["track"](row, quiet, chart, gain, offset, s)
            assert trail[1:3] == [{a: gain[x]}, {x: gain[x]}]
            if path[3] == y or i == 5:
                assert trail[3] == {path[3]: gain[x]}
            else:
                assert path[3] == rim and trail[3] == {
                    x: gain[x] - gain[rim],
                    rim: gain[rim],
                }
            if i == 5 and field == 2:
                far_a = sites[6 + (i + 1) % 6]
                assert path[1:] == [a, x, y, x, rim, x, a, far_a, 32670725]
                assert all(
                    values == {u: F(1, 2)}
                    for u, values in zip(path[1:9], trail[1:9], strict=True)
                )
                assert trail[9] == {far_a: F(-1, 2), 32670725: F(1)}
                impacts = LAB["impact"](row, quiet, chart, gain, offset, x, y, rim)
                assert impacts["off"] == ({x: F(1, 2)}, {y: F(1, 2)})
                for k in ("ring", "rim", "local"):
                    assert impacts[k] == ({x: F(1)}, {y: F(1, 2), rim: F(1, 2)})
    print(
        f"{size:,} individual unit-sign terminal banks. Nonzero labels following both routes: {dict(counts)}."
    )
    print(
        "All these unit-sign meters give a common stock gain throughout the working guide."
    )
    print(
        "With terminal gains up to two: six independent 770-launch totals +385,+385,+385,−385,−385,+385."
    )
    print(
        "The +1/2 signed work deposit continues intact on either outgoing route; the same meter also transports −1/2."
    )
    print(
        "Each independent hit makes two +1/2 deposits, and the local substitute does the same."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
