"""Select two local clocks and a receiving reporter from the paid door survey."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "read.py"))
LAB = CLOCK["LAB"]
PAIR = tuple(product((0, 1), repeat=2))


def calibration(level):
    row, chart, sites = LAB["panel"](level)
    a, b, y, z, receiver = sites[:5]
    data = LAB["load"](HERE.parent / "columns.json.gz")[str(level)]
    model = {
        h: CLOCK["certificate"](chart, row["sink"], h, data[str(h)])
        for h in (y, z, receiver)
    }

    def band(reader, grants, size):
        u, scale, _, err = model[reader]
        value = size * sum(
            (u[h] - scale * (h == reader)) * n for h, n in grants.items()
        )
        return -((err - value) // scale), (value + err) // scale

    def local(size):
        return {h: [band(h, {p: 1}, size) for p in (a, b)] for h in (y, z)}

    def reports(size):
        return {
            bits: band(receiver, {y: 1 + bits[0], z: 1 + 2 * bits[1]}, size)
            for bits in PAIR
        }

    def distinct(pairs):
        ordered = sorted(pairs)
        return all(v[1] < w[0] for v, w in zip(ordered, ordered[1:]))

    def budget(valid):
        n = 1
        while not valid(n):
            n += 1
        return n

    dose = budget(lambda s: all(distinct(v) for v in local(s).values()))
    packet = budget(lambda s: distinct(reports(s).values()))
    return row, chart, sites, dose, local(dose), packet, reports(packet)


def decode(count, bands):
    result = [i for i, (lo, hi) in enumerate(bands) if lo <= count <= hi]
    assert len(result) == 1
    return result[0]


def sensor(training, y, z):
    result = {}
    for h in (y, z):
        a, b = (bytes.fromhex(pages[str(h)]) for pages in training["samples"][str(h)])
        i = next(j for j, (u, v) in enumerate(zip(a, b)) if u % 8 != v % 8)
        start = 0 if h == y else len(bytes.fromhex(training["pooled"][str(h)]))
        result[h] = start + i, (a[i] % 8, b[i] % 8)
    return result
