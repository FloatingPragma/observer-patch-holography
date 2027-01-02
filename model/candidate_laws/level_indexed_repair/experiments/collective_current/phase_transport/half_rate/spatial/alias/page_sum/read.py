"""Mixed differences of the 52 pages and an exact spatial alias family."""

from collections import Counter
from fractions import Fraction
from itertools import groupby, product
from math import gcd
from pathlib import Path
from runpy import run_path

FIT = run_path(str(Path(__file__).resolve().parents[1] / "fit.py"))
LAB = FIT["LAB"]
MODES = tuple(FIT["HARMONICS"])


def pages(rows, scan):
    for centre in "fo":
        four = []
        for i, j in MODES:
            x = "o" if centre == "f" else "f"
            key = (x if i else centre) + centre + (x if j else centre)
            four.append(rows[key][1])
        assert all(len(p) == 52 and p.keys() == four[0].keys() for p in four)
        types = Counter()
        for w in four[0]:
            a, b, c, d = [bytes.fromhex(p[w]) for p in four]
            # Matching multisets before applying any site-dependent function.
            assert Counter((a, d)) == Counter((b, c))
            types[(a != b, a != c)] += 1
        assert types == {
            (False, False): 24 - 2 * scan,
            (True, False): 8,
            (False, True): 20 + 2 * scan,
        }
        print("Scan and centre", scan, centre, "page classes", types)


def grid(m):
    r = 4 * m - 1
    h = r * r
    q = 2 * (h - 1)
    assert q >= 16 and (h - 1) % (8 * m) == 0
    waves = {}
    for i, j in MODES:
        x, y = i * (2 * m - 1) + j * 2 * m, i * 2 * m + j * (2 * m - 1)
        harmonic = 1 + (i + j) * (h - 1)
        assert (x % 2, y % 2) == (i, j)
        assert harmonic**2 == 1 + q * (x * x + y * y)
        # At s=n/m the phase differs from the local cosine by an
        # integer multiple of 2 pi. Check both terms and its denominator.
        assert (harmonic - 1) % (2 * m) == 0 and (harmonic - 1) % 8 == 0
        waves[i, j] = (x, y, harmonic)
    assert q * Fraction(3, q) + 1 == 4 and 0 < Fraction(3, q) < 1
    return q, waves


def check_setting(key, books, waves):
    signs = [LAB["contacts"](books, *r) for r in LAB["READERS"]]
    a, b, coeff = FIT["solve"]([s[:2] for s in signs])
    for (x, y), aa, bb, observed in zip(FIT["POINTS"], a, b, signs, strict=True):
        values = []
        for k in range(12):
            odd = 0
            for mode, (u, v, h) in waves.items():
                val = FIT["scaled_cosine"](4 * (u * x + v * y) + h * (1 - 2 * k))
                odd += coeff[mode] * val * FIT["scaled_cosine"](h)
            assert odd == aa * FIT["parity"](k // 2)
            values.append(odd + bb * FIT["parity"](k))
        assert tuple(values) == observed
    # Centre at a quarter, in units sqrt(2). The B term vanishes.
    assert sum(coeff[m] * FIT["scaled_cosine"](waves[m][2]) for m in MODES) == a[1]
    if set(key) <= set("fo"):
        mode = (int(key[0] != key[1]), int(key[1] != key[2]))
        assert {k for k, v in coeff.items() if v} == {mode}
        costs = []
        for w, n, base in ((65255, 34, 50), (65165, 42, 62)):
            seq = bytes.fromhex(books[str(w)])
            groups = [
                len(list(g))
                for incoming, g in groupby(seq, lambda t: t % 8 >= 3)
                if incoming
            ]
            costs.append(abs(sum(groups[:n]) - base))
        assert tuple(costs) == mode
        assert waves[mode][2] == 1 + 8 * sum(costs)


def obstruction():
    # Check the residue cases in the proof, not a finite harmonic cutoff.
    candidates = {b for b in range(1, 97) if b % 3 == 1 and (b * b - 1) % 48 == 24}
    assert {b % 8 for b in candidates} == {3, 5}
    for b in candidates:
        x, y = (
            ((b - 1) // 6, (b + 1) // 4)
            if b % 8 == 3
            else ((b - 1) // 12, (b + 1) // 2)
        )
        assert x * y == (b * b - 1) // 24 and gcd(x, y) == 1
        assert (x if b % 8 == 3 else y) % 4 == 3
    assert (-1 - 1 - 1) % 3 == 0


def run():
    obstruction()
    q, waves = grid(1)
    assert q == 16 and tuple(waves.values()) == (
        (0, 0, 1),
        (1, 2, 9),
        (2, 1, 9),
        (3, 3, 17),
    )
    for m in (2, 4, 8, 12, 60):
        grid(m)
    raw = LAB["decompress"](LAB["FILE"].read_bytes())
    assert LAB["sha256"](raw).hexdigest() == LAB["DIGEST"]
    dataset = LAB["loads"](raw)
    for scan in (0, 1):
        rows = dataset[f"202/{scan}"]
        assert set(rows) == {"".join(t) for t in product("-bfo", repeat=3)}
        pages(rows, scan)
        for key, (_, books, _) in rows.items():
            check_setting(key, books, waves)
    print("All 3,840 later signs agree, including 3,360 from the mixed preparations.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
