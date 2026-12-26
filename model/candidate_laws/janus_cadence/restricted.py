"""Can selected launches pass the twelve-patch test? All arithmetic is binary."""

from collections import defaultdict

from . import design, law, readings, trial

CENTRES = (0, 1, 2, 5, 10, 13, 21, 26, 33, 42, 49, 58)
ALL = (1 << len(CENTRES)) - 1
LAUNCH = sum(1 << h for h in (1, 2, 31, 39, 42, 43, 48, 54, 57, 59, 62, 70, 71, 75))


def readers():
    return [m for h in CENTRES for m in readings.masks(h)[:2]]


def supports():
    """Group attainable vectors Mx by exactly which launch pairs are active."""
    masks = readers()
    image = {0}
    for h in range(80):
        v = sum((m >> h & 1) << j for j, m in enumerate(masks))
        if v not in image:
            image.update([p ^ v for p in image])
    groups = defaultdict(list)
    for p in image:
        support = sum(bool(p >> (2*i) & 3) << i for i in range(len(CENTRES)))
        groups[support].append(p)
    return dict(groups)


def candidates(groups):
    """For each slow set, retain every compatible fully active launch reading."""
    return {
        s: [p ^ q for p in group for q in groups[ALL ^ s]]
        for s, group in groups.items() if ALL ^ s in groups
    }


def errors(opening, length):
    """Per reader and rate, give rows that must annihilate the launch."""
    near = readings.neighbours(1)
    result = []
    for m in readers():
        # The response matrix is symmetric, so launching m gives its row.
        actual = readings.forecast(near, opening, m, length)
        plain = readings.forecast(near, 0, m, length)
        result.append([
            [actual[t] ^ plain[t // k] for t in range(1, length)] for k in (1, 2)
        ])
    return result


def survivors(opening, choices, length):
    """Solve E x = 0, M x = p by checking every relation on the stacked rows."""
    masks = readers()
    defects = errors(opening, length)
    for s, readings_at_launch in choices.items():
        rows = [v for j, pair in enumerate(defects) for v in pair[s >> (j//2) & 1]]
        rels = readings.dependencies(enumerate(rows + masks))
        checks = [rel >> len(rows) for rel in rels if rel >> len(rows)]
        for p in readings_at_launch:
            if all((p & check).bit_count() % 2 == 0 for check in checks):
                yield s, p


def anchored():
    """Opposite patches keep both instruments at their assigned rates on every launch."""
    openings = design.openings(readings.masks(0), readings.masks(58))
    choices = {s: ps for s, ps in candidates(supports()).items() if s & 1 and s < 1 << 11}
    return openings, choices


def compare(columns, centre):
    pair = readings.masks(centre)[:2]
    first, second = (readings.project(c, pair) for c in columns[:2])
    if not any(first):
        raise ValueError("Quiet launch")
    k = readings.rate(first, second)
    if k is None:
        return None, 1
    predictions = readings.predict(first, (0, 0), k, len(columns))
    miss = next((t for t, (p, _) in enumerate(predictions)
                 if readings.project(columns[t], pair) != p), None)
    return k, miss


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    batch = trial.Batch(14715000)
    scores = {}
    for arm in ("A", "B", "plain"):
        books, columns = batch.settle(trial.ARMS[arm], LAUNCH)
        if arm == "A":
            for order in (1, 2):
                assert books == law.settle(
                    1, batch.first, order=order, opening=trial.A, launch=LAUNCH
                )
        scores[arm] = {str(h): list(compare(columns, h)) for h in CENTRES}
    return batch.receipt(scores)


if __name__ == "__main__":
    import json

    print(json.dumps(collect(), indent=2))
