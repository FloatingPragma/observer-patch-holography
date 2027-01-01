"""Predict two terminal currents using N's first and seventh receipts."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = (
    HERE
    / "../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock"
)
C = run_path(str(CLOCK / "circulation/check.py"))
P = run_path(str(CLOCK / "half_step/read.py"))
R = C["R"]
N, W, PAYER, Z = R["LAB"]["CREW"]
GRID = P["GRID"]
LOOKUP = {C["forecast"](point): point for point in GRID}
INCREMENT = {W: 1, PAYER: -1, Z: 0}


def predict(word, doors, code):
    """Use only local records through the receipt named in each forecast."""
    old = R["reading"](R["BEGIN"])
    count = 0
    buffer = bytearray()
    first, seventh = [], []
    for entry in word:
        buffer.append(entry)
        if entry < 3:
            continue
        count += 1
        where = (count - 1) % 14
        if count == 1:
            assert doors[entry - 3] == W
        elif where == 1:
            first.append((old[1] + INCREMENT[doors[entry - 3]]) % 3)
        elif where == 7:
            old = R["reading"](code[bytes(buffer)])
            seventh.append(old)
        if where == 0:
            buffer.clear()
    assert count == 1 + 14 * len(first) and len(first) == len(seventh)
    return first, seventh


def compare(record, lab, training, code, paired):
    words = record["words"]
    chart = lab["chart"]
    first, seventh = predict(bytes.fromhex(words[str(N)]), chart[str(N)][1], code)
    doors = tuple(chart[str(v)][0].index(N) for v in C["LEAVES"])
    calibrated = C["train"](training["tickets"], doors)
    reports, _ = C["read_leaves"](
        tuple(bytes.fromhex(words[str(v)]) for v in C["LEAVES"]), doors, *calibrated
    )
    series = [LOOKUP[report] for report in reports]
    assert series[0] == R["reading"](R["BEGIN"])
    assert seventh == series[1:]
    if paired is None:
        # The short tour fixes the rule before either longer book.
        assert len(first) == 144
        assert sum(g == x[1] for g, x in zip(first, seventh, strict=True)) == 60
        return
    n = len(series) - 2
    assert n == (20736 if paired else 2304)
    rates = P["score"](series, control=not paired)
    assert rates[(0, 1)] == F(1, 16)
    success = sum(g == x[1] for g, x in zip(first[:-1], series[1:-1], strict=True))
    assert F(success, n) == (F(4, 9) if paired else F(5, 12))
    # Circularly shifting the guess by one gives two failure controls.
    residual = Counter(
        (x[1] - g) % 3 for g, x in zip(first[:-1], series[1:-1], strict=True)
    )
    assert residual[1] == residual[2] == (n - success) // 2
    same = sum(x == y for x, y in zip(series[:-2], series[1:-1], strict=True))
    assert F(same, n) == (F(1, 3) if paired else F(1, 4))
    corr = []
    for k in (1, 2):
        agree = sum(
            x[1] == y[1] for x, y in zip(series[:n], series[k : k + n], strict=True)
        )
        corr.append(F(3 * agree - n, 2 * n))
    assert corr == [F(1, 16), F(1, 256)]
    # The first-receipt bound is (1+2*(r1*r2^6)^(1/14))/3.
    lo, hi = F(38412, 100000), F(38413, 100000)
    assert ((3 * lo - 1) / 2) ** 14 < corr[0] * corr[1] ** 6 < ((3 * hi - 1) / 2) ** 14
    assert F(residual[1], n) < lo < hi < F(success, n)
    print("first", success, "of", n, "seventh", n, "changes", n - same, flush=True)


def paired_midpoint():
    """Positive posterior mixtures, with their center as the guess."""
    joint = Counter()
    for center in GRID:
        for atom, weight in ((None, 4), (0, 2), (1, 1), (2, 1)):
            p = {}
            for a, b in GRID:
                delta = (a - center[0]) % 3
                if b == center[1]:
                    p[a, b] = F(delta == 0, 2)
                else:
                    p[a, b] = F(1, 12) if atom is None else F(delta == atom, 4)
            assert sum(p.values()) == 1 and p[center] == max(p.values()) == F(1, 2)
            for x, y in product(GRID, repeat=2):
                joint[x, y] += F(weight, 72) * p[x] * p[y]
    for x, y in product(GRID, repeat=2):
        assert joint[x, y] * 9 == F(P["count"](x, y, False), 48)


def independent_midpoint():
    """K entries are (a + b sqrt(7)) / 36. Verify K² and the best decision."""

    def entry(x, y):
        a, b, c, d = (
            3 * int(P["question"](k, x) == P["question"](k, y)) - 1 for k in P["AXES"]
        )
        return 4 + b + c + d, a

    for x in GRID:
        entries = [entry(x, y) for y in GRID]
        assert tuple(map(sum, zip(*entries, strict=True))) == (36, 0)
        assert set(entries) == {(10, 2), (1, 2), (4, -1)} and 4**2 > 7
        assert entry(x, x) == (10, 2)
        for y in GRID:
            base = radical = 0
            for z in GRID:
                a, b = entry(x, z)
                c, d = entry(z, y)
                base += a * c + 7 * b * d
                radical += a * d + b * c
            assert radical == 0 and 16 * base == 36**2 * P["count"](x, y, True)


def main():
    assert (N, W, PAYER, Z) == (33358336, 32670721, 33363969, 33358343)
    assert len(LOOKUP) == 9
    paired_midpoint()
    independent_midpoint()
    R["panel"]()
    short = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    code = R["table"]()
    labs = R["LAB"]["read"]("books.json.gz")
    assert set(labs) == {"5/1", "6/-1"}
    for mount, lab in labs.items():
        compare(short[mount], lab, short[mount], code, None)
    for paired, data in ((False, json.loads(raw)), (True, P["load"]())):
        for mount, lab in labs.items():
            print(mount, "paired" if paired else "independent", end=" ")
            compare(data[mount], lab, short[mount], code, paired)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
