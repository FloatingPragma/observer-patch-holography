"""An ordinal test on the two archived cuts with commissioned electric pulses."""

import json
from itertools import combinations, product
from pathlib import Path

from ..clock_ring import measure as ring

HERE = Path(__file__).resolve().parent
CALLERS = [81, 320, 175, 179, 326]
RESPONDERS = [66, 72, 74, 79, 88, 107, 140, 144, 148, 172, 287, 323, 426]
SCALE = 10**8
LOW, HIGH = 10, 10000  # Absolute trigger in detector divisions.
LAST = 4


def first(trace, threshold):
    # A censored record means only "later than four".
    return next((i for i, a in enumerate(trace) if abs(a) > threshold), LAST + 1)


def splits(table, keys, low=LOW, high=HIGH):
    """5-bit word. Orient the test so caller 4 selects the right station."""
    out = {}
    for a, b in combinations(keys, 2):
        left = []
        for row in table:
            if first(row[a], high) < first(row[b], low):
                left.append(True)
            elif first(row[b], high) < first(row[a], low):
                left.append(False)
            else:
                break
        if len(left) != 5:
            continue
        if left[4]:
            a, b = b, a
            left = [not z for z in left]
        code = sum(1 << j for j in range(4) if left[j])
        if code:
            out.setdefault(f"{code:02d}", [a, b])
    return dict(sorted(out.items()))


def round_control():
    # The first four locations are the vertices of a regular tetrahedron.
    # The fifth is the origin. A plane crossing the ball can be realized
    # by two stations along a normal geodesic. Evaluate the Klein signs
    # exactly at x/4 (the locations here are supplied in the Klein ball).
    vertices = [v for v in product((-1, 1), repeat=3) if v[0] * v[1] * v[2] > 0]
    answers = []
    for mask in range(1, 15):
        subset = [v for i, v in enumerate(vertices) if mask & (1 << i)]
        normal = [sum(col) for col in zip(*subset)]
        scores = [
            2 * sum(a * b for a, b in zip(normal, x)) - (4 - len(subset))
            for x in [*vertices, (0, 0, 0)]
        ]
        assert 0 not in scores
        assert sum(1 << i for i, d in enumerate(scores) if d > 0) == mask
        answers.append(scores)
    return answers


def run():
    owners, edges, cols, corners, _ = ring.aperture()
    _, _, depth = ring.survey.restore()
    keys = CALLERS + RESPONDERS
    contacts = [edges[i] for i in keys]
    assert len(set().union(*contacts)) == 2 * len(keys)
    enrolled = {}
    for i, edge in enumerate(edges):
        faces = [j for j, col in enumerate(cols) if edge in col]
        if len(faces) == 2 and max(depth[j] for j in faces) <= 3:
            assert sum(cols[j][edge] for j in faces) == 0
            enrolled[i] = faces
    assert len(enrolled) == 179 and set(keys) <= enrolled.keys()
    paths = [ring.prepare(owners, contacts, side) for side in (0, 1)]
    log, engine = ring.transfer(edges, cols, corners, keys)
    table = []
    for i in CALLERS:
        row = {}
        for j in RESPONDERS:
            raw = log[i][j]
            marks = [round(x * SCALE) for x in raw]
            assert raw == log[j][i] and len(raw) == LAST + 1
            assert all(
                (x == 0 and m == 0) or abs(m) > LOW + 1
                for x, m in zip(raw, marks, strict=True)
            )
            assert all(abs(abs(m) - HIGH) > 1 for m in marks)
            assert first(marks, LOW) == next(
                (t for t, x in enumerate(raw) if x), LAST + 1
            )
            row[j] = marks
        table.append(row)
    signs = splits(table, RESPONDERS)
    assert len(signs) == 15
    assert signs == splits(table, RESPONDERS, LOW - 1, HIGH + 1)
    assert signs == splits(
        [{j: [-a for a in r] for j, r in row.items()} for row in table], RESPONDERS
    )
    assert not splits([{j: [0] * 5 for j in RESPONDERS}] * 5, RESPONDERS)
    raw_survey = ring.survey.HERE / "ports.json"
    meta = json.loads(raw_survey.read_text())
    return dict(
        release="20261203-electric-seams-v1",
        manifests=meta["manifests"],
        survey_sha256=ring.digest(raw_survey),
        engine_sha256=engine,
        callers=CALLERS,
        responders=RESPONDERS,
        stations=[dict(port=i, owners=edges[i], faces=enrolled[i]) for i in keys],
        calibration_paths=paths,
        forward_minus_parked_1e8=table,
        trigger_interval_1e8=[LOW, HIGH],
        first_at_high=[
            [
                first(row[j], HIGH) if first(row[j], HIGH) <= LAST else None
                for j in RESPONDERS
            ]
            for row in table
        ],
        partitions=signs,
        partitions_at_1e3_divisions=len(splits(table, RESPONDERS, 1000, 1000)),
        partitions_at_1e5_divisions=len(splits(table, RESPONDERS, 100000, 100000)),
        delete_one={
            j: len(splits(table, [k for k in RESPONDERS if k != j])) for j in RESPONDERS
        },
        tetrahedron_control=round_control(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled")
    print(json.dumps(run(), indent=2))
