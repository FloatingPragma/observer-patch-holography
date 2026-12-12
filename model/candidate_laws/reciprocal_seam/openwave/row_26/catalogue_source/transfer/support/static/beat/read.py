"""Local order parity on a stationary electric cut with two charge controls."""

import argparse
from cmath import exp, phase
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from sympy import Matrix
from .. import read as star

HERE = Path(__file__).resolve().parent
SCALE = 10**10
COUNTS = (0, 1, 2, 7, 18)


def parity(angle, m):
    # The even and odd banks project out all-early versus all-late.
    z = exp(1j * float(angle))
    return [round(SCALE * (0.5 + t / 2**m)) for t in (z.real, z.imag)]


def decode(bank, m):
    return complex(*(2**m * (x / SCALE - 0.5) for x in bank))


def assay(geometry, row):
    links, owners, D, C, _ = geometry
    centres = row["centres"]
    inside = set(centres + row["donors"])
    p = Matrix([-int(x in inside) for x in owners])
    initial = {
        i: 5
        if i in centres
        else 1
        if i in row["donors"]
        else 4
        if i in star.UPPERS
        else 0
        for i in owners
    }
    word = tuple(links.index(tuple(sorted(e))) for e in row["swaps"])
    m = len(word)
    assert len(set(sum(row["swaps"], []))) == 2 * m and m in (5, 6)
    loads = []
    preload = ()
    for j in range(3):
        if j:
            t = star.source.path(
                centres[j - 1], star.UPPERS[j - 1], links, range(len(links))
            )
            preload += t + t[-2::-1]
        background, stocks, _ = star.source.stroke(initial, links, preload)
        assert all(stocks[i] == 1 and stocks[k] == 0 for i, k in row["swaps"])
        jump, after, _ = star.source.stroke(stocks, links, word)
        assert jump == D.T * p and not any(C.T * jump)
        assert jump.dot(jump) == m
        assert star.source.stroke(after, links, word[::-1])[1] == stocks
        total = Matrix([star.source.Q[x] for x in initial.values()]) + D * background
        assert total == Matrix([star.source.Q[x] for x in stocks.values()])
        cross = int(p.dot(total))
        assert cross == -3 * j
        price = Q(int(jump.dot(jump)) + 2 * cross, 36)
        banks = [parity(-n * price / 3, m) for n in COUNTS]
        signals = [decode(b, m) for b in banks]
        for n, z in zip(COUNTS, signals, strict=True):
            assert abs(abs(z) - 1) < 5e-9
            assert abs(phase(z / signals[0]) + float(n * price / 3)) < 1e-8
        loads.append(
            dict(enclosed=-cross, preload=list(preload), work=str(price), banks=banks)
        )

    def read(j, k):
        banks = loads[j]["banks"]
        return decode(banks[k], m) / decode(banks[0], m)

    unit = phase(read(1, 1) / read(0, 1)) / 6
    assert abs(unit - 1 / 108) < 4e-9
    for k, n in enumerate(COUNTS):
        assert abs(read(2, k) / read(0, k) - exp(12j * n * unit)) < 1e-6
    assert abs(3 * m * unit - float(Q(row["work"]))) < 8e-8
    return dict(
        centres=centres,
        exchanges=m,
        contacts=row["swaps"],
        calibrations=loads,
        unit_from_banks=round(unit, 12),
    )


def run(collider=None):
    data = json.loads(star.OUT.read_bytes())
    geometry = star.chart(collider)
    out = [assay(geometry, row) for row in data["choices"]]
    assert len(out) == 5
    return {
        **{k: data[k] for k in ("release", "run", "blocks", "manifest_sha256", "lead")},
        "parent_sha256": sha256(star.OUT.read_bytes()).hexdigest(),
        "counts": list(COUNTS),
        "denominator": SCALE,
        "contacts": out,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    records = run(args.collider)
    if args.verify:
        assert records == json.loads((HERE / "readings.json").read_bytes())
        print("Verified five native cut clocks and the held charge control.")
    else:
        print(json.dumps(records, indent=2))
