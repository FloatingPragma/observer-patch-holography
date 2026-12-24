"""Reciprocal Hinge survey. Only the controller and scorer see screen addresses."""

from collections import Counter
import json

from ..run import targets
from ..screen import Screen
from .field import unfold
from .field_replay import recorded_edge
from .front import prepare
from .ranging import predict, read, ratios

SOURCES = (4095, 3419, 3751, 3675, 3239, 3163, 3495)
NEAR = (4092, 3416, 3749, 3674, 3236, 3161, 3494)
STATIONS = SOURCES + (4019, 4027, 3235, 3155, 3899, 3891)
SEED = 14130210
STOP = 28


def design(chart, i, j):
    x, y, side = chart[STATIONS[i]][:3]
    u, v, other = chart[STATIONS[j]][:3]
    assert side == other == 0 and not (x - u) % 2 and not (y - v) % 2
    a, b = (x - u) // 2, (y - v) // 2
    n = max(abs(a), abs(b), abs(a + b))
    k = min(abs(a), abs(b), abs(a + b))
    assert n <= 6
    return n, a * a + a * b + b * b, ratios(k, n - k)


def measure(s, opening, digest, i):
    edge = None if i is None else (SOURCES[i], NEAR[i])
    book, sha = recorded_edge(s, opening, targets(s, "hinge"), STOP, digest, edge)
    rows = {}
    for j, h in enumerate(STATIONS):
        if j == i:
            continue
        sums = book[:, h].sum(axis=1).tolist()
        values = sums[1::2]
        gain = (-1) ** j * (j + 17)
        reading = read([gain * v for v in values])
        assert reading == read(values)
        rows[j] = (reading, read(sums[::2]))
    return rows, sha


def score(chart, records, predictions):
    counts = Counter()
    for i, rows in records.items():
        for j, (found, shifted) in rows.items():
            n, r, t = design(chart, i, j)
            if i >= 3 and predictions is not None:
                options = predictions[i, j]
                assert bool(options) == (n >= 3)
                if n >= 3:
                    counts["reserved"] += 1
                    counts["predicted"] += int(
                        found is not None and options == [found.ratios]
                    )
            if n >= 3:
                counts["in_band"] += 1
                counts["positions"] += int(found == (n, r, t))
                counts["accepted"] += int(found is not None)
                counts["shifted_accept"] += int(shifted is not None)
                counts["shifted_match"] += int(shifted == (n, r, t))
            else:
                counts["too_early"] += 1
                counts["early_accept"] += int(found is not None)
    return dict(counts)


def run(s, chart, seed, irregular=False):
    aligned, raw, code, digest = prepare(s, chart, seed)
    opening = raw if irregular else aligned
    records = {}
    hashes = {}
    blank, hashes["blank"] = measure(s, opening, digest, None)
    for i in range(3):
        records[i], hashes[str(SOURCES[i])] = measure(s, opening, digest, i)
    anchors = []
    forecasts = None
    if not irregular:
        for i in range(3):
            row = {i: 0}
            for j, (found, _) in records[i].items():
                if found is None:
                    raise ValueError(f"No anchor range {i} to {j}")
                row[j] = found.squared
            anchors.append(row)
        forecasts = predict(anchors, range(3, len(SOURCES)))
    for i in range(3, len(SOURCES)):
        records[i], hashes[str(SOURCES[i])] = measure(s, opening, digest, i)

    def table(index):
        return [
            [
                (
                    0
                    if j == i
                    else None if records[i][j][0] is None else records[i][j][0][index]
                )
                for j in range(len(STATIONS))
            ]
            for i in range(len(SOURCES))
        ]

    return dict(
        seed=seed,
        frame=None if irregular else code,
        scores=score(chart, records, forecasts),
        blank_accept=sum(x is not None for x, _ in blank.values()),
        front=table(0),
        squared=table(1),
        hashes=hashes,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    chart = unfold(s, SOURCES[0], 40)
    return dict(
        stations=list(STATIONS),
        neighbours=list(NEAR),
        runs=[
            run(s, chart, SEED),
            run(s, chart, SEED + 1),
            run(s, chart, SEED + 1, True),
        ],
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
