"""Fresh survey and sealed prediction from two separate Fold services."""

from collections import defaultdict
from hashlib import sha256
import json

from sympy import Matrix, eye
from .. import architecture
from .sparse import plans
from .release import all_records, issue, reference, HERE


def questions(n):
    rows, arms = plans(n)
    groups = defaultdict(set)
    for x in set().union(*rows[0]):
        early = tuple(h for h, row in enumerate(rows) if x in set().union(*row[:3]))
        groups[early].add(x)
    families = [groups[k] for k in sorted(groups)]
    first = [min(group - arms[0]) for group in families]
    second = [min(group - arms[1] - {s}) for group, s in zip(families, first)]
    return first, second


def cover_read(report, keys, limit):
    reading = []
    for h in range(len(report)):
        row = report[h]
        marker = [j for j, page in enumerate(row) for name in page if name not in keys]
        assert len(marker) == 1
        reading.append(int(marker[0] < limit))
    return reading


def appointment(n, j, label, seed, addresses, digest):
    g = architecture.bind()[n]
    keys = {addresses[v] for v in plans(n)[1][j]}
    signal = addresses[label]
    assert signal not in keys
    reports, raw = issue(g, seed, False, keys | {signal})
    assert issue(g, seed, True, keys | {signal}) == (reports, raw)
    digest.update(raw)
    return cover_read(reports, keys, (3, 5)[j])


def stream(n, addresses, count, seed):
    key = addresses[min(addresses)]
    g = architecture.bind()[n]
    pos = 0
    values = []
    digest = sha256()
    for _ in range(128):
        while True:
            index = 0
            for _ in range((count - 1).bit_length()):
                if pos >= 16384:
                    raise RuntimeError("Too many rejections")
                report, raw = issue(g, seed + pos, False, {key})
                assert issue(g, seed + pos, True, {key}) == (report, raw)
                digest.update(raw)
                pos += 1
                index = 2 * index + int(report[0][0][key] > 0)
            if index < count:
                values.append(index)
                break
    return values, digest.hexdigest()


def weights(calibration, observations):
    D = Matrix(calibration)
    B = D.T * (D * D.T).inv()
    Y = Matrix(observations)
    assert D * B == eye(D.rows)
    W = Y * B
    assert W * D == Y
    assert all(v >= 0 and v.is_integer for v in W)
    assert all(sum(row) == 16 for row in W.tolist())
    return W


def predict(calibrations, obs):
    W = weights(calibrations[0], obs)
    return [[int(v) for v in row] for row in (W * Matrix(calibrations[1])).tolist()]


def execute(n, j):
    addresses, _ = all_records(n)
    names = questions(n)
    base = 590000000 if n == 20 else 600000000
    selection, salt = stream(n, addresses, len(names[0]), base + 50000)
    digest = sha256()
    if j == 0:
        D = [
            [
                appointment(n, k, x, base + k * 1000 + r, addresses, digest)
                for r, x in enumerate(panel)
            ]
            for k, panel in enumerate(names)
        ]
    else:
        stored = expected(n, 0)
        assert stored["selection"] == salt
        D = tables(n)
    raw = [
        appointment(n, j, names[j][i], base + 2000 + 1000 * j + r, addresses, digest)
        for r, i in enumerate(selection)
    ]
    obs = [
        [sum(column) for column in zip(*raw[start : start + 16])]
        for start in range(0, len(raw), 16)
    ]
    if j == 0:
        other = predict(D, obs)
        assert D == tables(n)
        result = dict(observed=obs, prediction=other)
    else:
        assert obs == stored["prediction"]
        assert weights(D[1], obs) == weights(D[0], stored["observed"])
        result = dict(observed=obs)
    result.update(digest=digest.hexdigest(), selection=salt)
    assert result == expected(n, j)
    return len(obs) * n


def tables(n):
    return [[[int(x) for x in word] for word in panel] for panel in reference(n)["D"]]


def expected(n, j):
    file = HERE / ("withheld.json" if j else "forecast.json")
    return json.loads(file.read_text())[str(n)]
