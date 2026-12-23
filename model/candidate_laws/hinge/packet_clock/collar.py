"""What fraction of a shared bit can one, two or three remote Hinge stations read?"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from .. import law
from ..screen import Screen
from .erasure import ROOT, Stations, run, switched

RING = (16383, 16380, 16374, 16375, 16373, 16381)
SETTINGS = list(product(range(2), repeat=3))


def bit(counts):
    a, b, c = counts[:3]
    x = (b - c + 1) // 2
    y = b - 3 - x
    z = 4 + x - a
    if (x, y, z) not in SETTINGS or c != 4 + y - x:
        raise ValueError("Unresolved ring reading")
    return (x + y + z) % 2


def classes(records, bits):
    # Combine only equal delivered symbols. Labels are revealed after grouping.
    groups = defaultdict(list)
    for r, b in zip(records, bits, strict=True):
        groups[tuple(r)].append(b)
    rows = sorted((v.count(0), v.count(1)) for v in groups.values())
    assert all(a == b or not a * b for a, b in rows)
    # Balanced panel. The least attainable error sums the smaller masses.
    errors = sum(min(a, b) for a, b in rows)
    erased = sum(a + b for a, b in rows if a == b)
    assert erased == 2 * errors
    assert sum(a for a, b in rows if not b) == sum(b for a, b in rows if not a)
    # Reference weights 3:1. Compare the uniform and reversed tilts to it.
    # Report the ratio inside the 16th root in exp(change of surprisal).
    ratios = []
    for even in (2, 1):
        ratio = Q(1)
        for a, b in rows:
            ref = 3 * a + b
            new = even * a + (4 - even) * b
            ratio *= Q(ref, 16) ** (ref - new)
        ratios.append(str(ratio))
    return dict(
        classes=[list(v) for v in rows],
        carried=str(Q(8 - erased, 8)),
        least_error=str(Q(errors, 8)),
        ratios=ratios,
    )


def audit(panel):
    counts = [row["counts"] for row in panel]
    bits = [bit(q) for q in counts]
    assert bits == [sum(s) % 2 for s in SETTINGS]
    assert len({row["first"] for row in panel}) == 1
    assert len({row["signs"] for row in panel}) == 1
    assert all(sum(q) == 24 for q in counts)
    assert all(
        np.array_equal(
            np.array(q) - counts[0],
            np.array(s) @ (np.array(counts)[[4, 2, 1]] - counts[0]),
        )
        for q, s in zip(counts, SETTINGS, strict=True)
    )

    def balanced(xs):
        a, b = [
            Counter(x for x, parity in zip(xs, bits, strict=True) if parity == i)
            for i in (0, 1)
        ]
        return a == b

    assert balanced([row["strength"] for row in panel])
    for ray in range(6):
        lines = [row["sums"][ray] for row in panel]
        recovered = [row["votes"][ray] for row in panel]
        assert recovered == counts
        for column in range(6):
            symbols = [row[column] for row in lines]
            assert balanced(symbols)
            # Counts and raw residues induce exactly the same partition.
            assert all(
                (u == v) == (a[column] == b[column])
                for a, u in zip(counts, symbols, strict=True)
                for b, v in zip(counts, symbols, strict=True)
            )
        result = [classes([r[:k] for r in lines], bits) for k in (1, 2, 3)]
        if ray == 0:
            baseline = result
        else:
            assert result == baseline
    return baseline


def raw_control(panel, stations):
    # A more informative station record can split a tied class.
    parity = [bit(row["counts"]) for row in panel]

    def mistakes(channel):
        classes = defaultdict(Counter)
        for row, b in zip(panel, parity, strict=True):
            classes[tuple(channel(row))][b] += 1
        return sum(min(v[0], v[1]) for v in classes.values())

    result = {}
    for name, reading in (("last", lambda x: x[-1]), ("book", tuple)):
        result[name] = [
            [
                mistakes(lambda row: [reading(row["windows"][i]) for i in ray[:k]])
                for k in (1, 2, 3)
            ]
            for ray in stations
        ]
    return result


def prefixes(panel, stations):
    # All settings, every prefix. Keep every observed cell of each partition.
    result = {}
    for ray in stations:
        station = ray[0]
        changes = {}
        prev = None
        for t in range(1, 37):
            by_record = {}
            for index, row in enumerate(panel):
                report = tuple(row["windows"][station][:t])
                by_record.setdefault(report, []).append(index)
            cells = list(by_record.values())
            if cells != prev:
                changes[str(t)] = cells
                prev = cells
        result[str(station)] = changes
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(6)
    assert set(np.flatnonzero((s.homes == ROOT).any(axis=1))) == set(RING)
    net = Stations(s, RING)
    assert len(net.receivers) == 36
    stations = [[net.routes[h][ray][0] for h in RING] for ray in range(6)]
    base, pilot = run(net, law.opening(s, 14130193), ROOT, steps=1)
    panel = []
    for x, y, z in SETTINGS:
        op = base
        for i, yes in enumerate((x, y, 1 - x, 1 - y, z, 1 - z)):
            if yes:
                op = switched(s, op, RING[i], RING[(i + 1) % 6])
        row, _ = run(net, op, ROOT, panel=True)
        words = dict(zip(sorted(net.receivers), row["residues"], strict=True))
        panel.append(
            dict(
                windows=row["windows"],
                sha256=row["sha256"],
                first=row["early_sha256"],
                signs=row["signs_sha256"],
                strength=row["strength"],
                counts=[row["truth"][str(h)] for h in RING],
                sums=[[words[i] for i in homes] for homes in stations],
                votes=[
                    [row["answers"][str(h)]["votes"][ray] for h in RING]
                    for ray in range(6)
                ],
            )
        )
    aperture = audit(panel)
    compact = [
        dict(
            sha256=row["sha256"],
            strength=row["strength"],
            counts=row["counts"],
            sums=row["sums"],
        )
        for row in panel
    ]
    return dict(
        pilot=pilot,
        stations=stations,
        early_sha256=panel[0]["first"],
        signs_sha256=panel[0]["signs"],
        records=compact,
        aperture=aperture,
        raw_errors_in_eight=raw_control(panel, stations),
        prefixes=prefixes(panel, stations),
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
