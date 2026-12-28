"""Audit the two private delay models independently of the held answers."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .compare import calibrate, links
    from .panels import archive, disclose, panels, settings
else:
    sys.path.insert(0, str(HERE))
    from compare import calibrate, links
    from panels import archive, disclose, panels, settings


def deficit(group, near, cutoff):
    listener, books, _ = group
    wires = {(h, i) for h in books for i in near[h] if i in books}
    assert all((i, h) in wires for h, i in wires)
    connected = {listener}
    while True:
        grown = connected | {i for h, i in wires if h in connected}
        if connected == grown:
            break
        connected = grown
    assert connected == set(books)
    g, _, _ = links(books, listener, cutoff)
    basis = calibrate(g)
    # Check that every retained relation kills a common delay as
    # well as independent changes in station origins.
    for row in basis.values():
        assert row.keys() <= wires
        assert sum(row.values()) == 0
        assert not any(balance(row).values())
    result = len(wires) - len(books) - len(basis)
    assert result >= 0
    return result


def balance(row):
    ends = Counter()
    for (a, b), value in row.items():
        ends[a] -= value
        ends[b] += value
    return ends


def audit():
    histogram = Counter()
    for config, sites in zip(settings(), archive(), strict=True):
        near = {h: s["near"] for h, s in sites.items()}
        for panel in panels(near):
            data = disclose(sites, panel)
            if isinstance(data, int):
                continue
            for i, group in enumerate(data):
                n = deficit(group, near, bool(i))
                histogram[config["stock"], n] += 1
    return histogram


if __name__ == "__main__":
    print(audit())
