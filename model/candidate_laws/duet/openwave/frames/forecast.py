"""Predict the two destructive outputs with four local tables from home 0."""

import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.receipts import same
from ..calorimeter import flight
from ..free_age import release
from . import launch, survey

OUT = Path(__file__).with_suffix(".json")
MESH = survey.GRAPH[0]
PAIRS = MESH.pair.tolist()
FACES = [np.flatnonzero(survey.GRAPH[2][:, f]).tolist() for f in range(12)]
MEMBERS = [[x for k in indices for x in PAIRS[k]] for indices in FACES]
PORT = MESH.port.tolist()
MODELS = ("ordered", "terminal_only", "reverse_order", "reverse_on_descent")


def calibration(records):
    """Express both launch and measurement in the three output coordinates."""
    base = survey.contrast(records["base_0"])
    turns = {}
    for j in survey.CONTACTS[0]:
        p = PORT[PAIRS.index([0, j])]
        h = survey.contrast(records[f"hold_0_{j}"]) @ np.linalg.inv(base)
        turns[p, 1] = h
        turns[p, -1] = np.linalg.inv(h)
    # The double departs on setting 0 in the calibration cancellation.
    finish = PORT[PAIRS.index([0, survey.SUPPORT[0][-1]])]
    launches, reads = [], []
    for col, j in enumerate(survey.CONTACTS[0]):
        p = PORT[PAIRS.index([0, j])]
        h = turns[p, -1]
        launches.append(h @ h @ base[:, col])
        reads.append(np.eye(3)[col] @ h @ h @ h @ turns[finish, 1])
    for vectors in (launches, reads):
        np.testing.assert_allclose(vectors, [vectors[0]] * 3, atol=1e-11, rtol=0)
    x, y = launches[0], reads[0]
    assert abs(y @ x - 1) < 1e-11
    return x, y, turns


def predict(cal, word):
    x, y, turns = cal
    sequence = [turns[p, s] for p, s, _, _ in word]
    changed = [turns[p, -s if down else s] for p, s, down, _ in word[:-1]]
    estimates = []
    for prior in (sequence[:-1], [], sequence[-2::-1], changed):
        v = x.copy()
        for action in prior:
            v = action @ v
        value = float((1 + y @ sequence[-1] @ v) / 2)
        assert -1e-10 < value < 1 + 1e-10
        estimates.append(max(min(value, 1.0), 0.0))
    return estimates


def follow(rows, start, cal, geometry=None):
    """No terminal prices, probabilities, work answers or tags enter predict()."""
    holder = start
    word = []
    path = [holder]
    questions = ticks = 0
    for n, row in enumerate(rows):
        kind, k, setting, mask, outcome = row[:5]
        if flight.KINDS[kind] == "face":
            homes = sorted(set(MEMBERS[k]))
        else:
            homes = PAIRS[k]
        if holder not in homes:
            continue
        i = homes.index(holder)
        questions += 1
        ticks += (mask >> i) & 1
        result = flight.OUT[outcome]
        if result not in ("odd", "strict"):
            continue
        assert kind == 0 and mask == 3
        angle = (2 * setting - 1) * (1 - 2 * i)
        moved = result == "odd" and len(row) == 7
        word.append((PORT[k], angle, moved and i == 1, moved))
        if result == "strict":
            predictions = predict(cal, word)
            if geometry is not None:
                predictions.append(geometry(cal, word, path))
            assert len(row) == 9
            return dict(
                predicted=predictions,
                tag=row[7 + 1 - i],
                detector=homes[1 - i],
                slot=1 - i,
                questions=questions,
                ticks=ticks,
                stop=n + 1,
                moves=len(path) - 1,
                holds=len(word) - len(path),
                homes=sorted(set(path)),
            )
        if moved:
            holder = homes[1 - i]
            path.append(holder)
        else:
            assert len(row) == 5
    raise ValueError("No cancellation")


def summary(results):
    if not results:
        raise ValueError("Empty panel")
    tags = np.array([r["tag"] == 4 for r in results], float)
    assert all(r["tag"] in (0, 3, 4) for r in results)
    values = np.array([r["predicted"] for r in results])
    actual = values[:, 0]
    losses = (values - tags[:, None]) ** 2
    scores = {}
    for k, key in enumerate(MODELS):
        q = values[:, k]
        sd = sqrt(float(4 * sum((q - actual) ** 2 * actual * (1 - actual))))
        scores[key] = dict(
            loss=float(losses[:, k].mean()),
            excess=float(sum(losses[:, k] - losses[:, 0])),
            predicted_excess=float(sum((q - actual) ** 2)),
            conditional_sd=sd,
        )
    return dict(
        runs=len(results),
        tag4=int(sum(tags)),
        expected=float(sum(actual)),
        tag_sd=sqrt(float(sum(actual * (1 - actual)))),
        travelled=sum(r["moves"] > 0 for r in results),
        visited=sorted(set().union(*(r["homes"] for r in results))),
        detectors=sorted({r["detector"] for r in results}),
        **{
            key: sum(r[key] for r in results)
            for key in ("questions", "ticks", "moves", "holds")
        },
        scores=scores,
    )


def earlier(cal):
    runs = []
    raw = gzip.decompress(release.PATH.read_bytes())
    for _, rows, _ in json.loads(raw):
        compact = [r[:5] + r[7:] for r in rows]
        runs.append(follow(compact, 1, cal))
    travelling = [r for r in runs if r["moves"]]
    assert len(runs) == release.N
    old = gzip.decompress(flight.ARCHIVE.read_bytes())
    trips, errors = [], []
    for _, guided, free, audit in json.loads(old):
        trial = follow(guided + free, 1, cal)
        errors.append(abs(trial["predicted"][0] - audit))
        trips.append(trial)
    assert len(trips) == flight.N and max(errors) < 1e-10
    diagnostics = {}
    for label, panel in (("all", runs), ("moved", travelling)):
        likelihood = {}
        for i, name in enumerate(MODELS):
            values = [
                r["predicted"][i] if r["tag"] == 4 else 1 - r["predicted"][i]
                for r in panel
            ]
            likelihood[name] = sum(log(y) for y in values) if min(values) > 0 else None
        diagnostics[label] = likelihood
    return dict(
        free_sha256=sha256(raw).hexdigest(),
        flight_sha256=sha256(old).hexdigest(),
        free_partner=summary(runs),
        free_moved=summary(travelling),
        free_log_likelihood=diagnostics,
        guided_flights=summary(trips),
        max_flight_error=max(errors),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source = json.loads(survey.OUT.read_text())["1"]["records"]
    cal = calibration(source)
    history = earlier(cal)
    raw = gzip.decompress(launch.OUT.read_bytes())
    trials = json.loads(raw)
    assert len(trials) == launch.N
    arms = {0: [], 13: []}
    errors = []
    for n, (s, rows, native) in enumerate(trials):
        assert s == 2 * (n % 2) - 1
        for start, records in arms.items():
            entry = follow(rows, start, cal)
            errors.append(abs(native[entry["slot"]] - entry["predicted"][0]))
            records.append(entry)
        left, right = (r[-1] for r in arms.values())
        assert left["stop"] == right["stop"] and left["slot"] != right["slot"]
    assert max(errors) < 1e-10
    return dict(
        prior=history,
        sha256=sha256(raw).hexdigest(),
        max_native_error=max(errors),
        opening_0=summary(arms[0]),
        opening_13=summary(arms[13]),
        prefix_lengths=[
            min(r["stop"] for r in arms[0]),
            max(r["stop"] for r in arms[0]),
        ],
        total_questions=sum(len(r) for _, r, _ in trials),
        first_from_0=arms[0][0],
        first_from_13=arms[13][0],
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Free detector comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
