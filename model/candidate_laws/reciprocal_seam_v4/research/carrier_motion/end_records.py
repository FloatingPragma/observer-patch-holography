"""Level 2 v4 follow-up, two local label probabilities per trial at most.

The decoder receives only the labelled single and sequential frequencies.
The starting times and the independent follow-up cuts stay in this generator.
"""

import json

import numpy as np
from scipy.linalg import expm

from . import bodies, end_span, registration

BASE = registration.HERE
PILOT = BASE / "flight.json"
FIRST = BASE / "bodies.json"
DATA = BASE / "end_records.json"
DIGITS = 10**12
# Marks are study codes. Zero is the common release in each private list.
NAMES = {
    152: {0: 0, 37: 4, 16: 1, 85: 3},
    153: {0: 0, 71: 3, 45: 4, 26: 1},
}
FUTURE = 85
HELD = [0, 4, 12, 16, 19, FUTURE]


def source(mounted=False):
    record, _, links, _ = registration.source(2, mounted=mounted)
    assert record == json.loads(FIRST.read_bytes())["source"]
    assert (
        registration.digest(FIRST)
        == "b80abd8269db4b760be53f9ecd1fa7fbc5d30337c31b2208bd3eeb722ec5bdcd"
    )
    assert (
        registration.digest(PILOT)
        == "43dd3f393de32a208daca76dbe4960062a882137d6412ef9a5736a1b1d51ec98"
    )
    archive = registration.RUNS / "level2-seed2026120113.npz"
    with np.load(archive, allow_pickle=False) as f:
        assert len(f["primary_rows"]) == 320 and np.all(f["primary_rows"][:, 47] == 1)
    assert [
        links[p, q][1] for p, q in zip(registration.GUIDE, registration.GUIDE[1:])
    ] == [25, 24, 23, 4]
    return {
        **record,
        "sealed": 320,
        "pilot_sha256": registration.digest(PILOT),
        "held_19_sha256": registration.digest(FIRST),
    }


def apparatus():
    sector, order, _ = bodies.apparatus(bodies.LAUNCH, 1)
    assert bodies.PAIRS == end_span.support.PAIRS
    assert sector.layers == ((0,), (1,), (2,), (3,))
    evolution = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    period = evolution[3] @ evolution[2] @ evolution[1] @ evolution[0]
    return sector, order, period


def selections(sector, home):
    # Build the instrument from the home label only, in native word order.
    idx = sector.owners.index(home)
    labels = np.array([w[idx] for w in sector.words])
    return np.stack([labels == k for k in (0, 1, 5)])


def rates_for(launch, period, p, visits):
    # Retain every outcome, including a vacant home. Each pair of stops
    # is measured on fresh copies. Use unnormalized branches at stop one.
    hist = [launch]
    for _ in range(visits):
        hist.append(period @ hist[-1])
    one = abs(np.array(hist)) ** 2 @ p.T
    two = []
    for i in range(visits):
        branches = p * hist[i]
        for _ in range(i + 1, visits + 1):
            branches = branches @ period.T
            two.append(abs(branches) ** 2 @ p.T)
    return one, np.array(two).reshape(-1, 9)


def report(launch, period, p):
    one, two = rates_for(launch, period, p, end_span.VISITS)
    rates = np.concatenate((one.ravel(), two.ravel()))
    assert len(rates) == end_span.M
    return np.rint(DIGITS * rates).astype(np.int64).tolist()


def controls(order):
    # Both arms have identical placement probabilities. Only their
    # relative phase on the first active lower link changes.
    for sign in (-1, 1):
        a = np.zeros(20, complex)
        a[order[bodies.PAIRS.index((0, 4))]] = 1 / np.sqrt(2)
        a[order[bodies.PAIRS.index((0, 3))]] = sign * 1j / np.sqrt(2)
        yield a


def make():
    sector, order, period = apparatus()
    teams = {}
    for home, names in NAMES.items():
        p = selections(sector, home)
        marks = {
            str(code): report(
                np.linalg.matrix_power(period, n) @ sector.launch(), period, p
            )
            for code, n in names.items()
        }
        teams[str(home)] = {
            "marks": marks,
            "phase_controls": [report(a, period, p) for a in controls(order)],
        }
    return {
        "scope": "Born frequencies of local label instruments on fresh v4 releases, rounded once. The archive supplies the guide. No trajectory or elapsed stop label is read by the decoder.",
        "source": source(),
        "scale": DIGITS,
        "outcomes": end_span.LABELS,
        "visits": end_span.VISITS,
        "order": "Singles in increasing stop order, then the pairs of distinct stops in lexicographic order, earlier outcome first. Four local continuing writes per sweep.",
        "homes": teams,
    }


def reference():
    sector, order, _ = apparatus()
    direct = {t: abs(sector.evolve(t)[order]) ** 2 for t in HELD}
    reserved = np.array(
        [x["joint"]["arrival"] for x in json.loads(FIRST.read_bytes())["terminal"]]
    )
    assert abs(direct[19] - reserved).max() < 1e-12
    direct[19] = reserved
    return direct, [
        abs(sector.evolve(1, initial=a)[order]) ** 2 for a in controls(order)
    ]


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
