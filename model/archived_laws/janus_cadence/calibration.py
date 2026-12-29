"""Three shared releases. Each home uses its own next response only."""

from collections import Counter
import json
from pathlib import Path

from ..janus_carry.trial import bit
from . import pilot, trial

RECORD = Path(__file__).with_name("calibration.json")


def labels(near):
    stars = [(h, *row) for h, row in enumerate(near)]
    touching = [[star for star in stars if h in star] for h in range(len(near))]
    fixed = {}

    def allowed(h):
        excluded = set()
        for star in touching[h]:
            values = [fixed[j] for j in star if j in fixed]
            excluded.update(values)
            if len(values) == 3:
                excluded.add(values[0] ^ values[1] ^ values[2])
        return sorted(set(range(8)) - excluded)

    while len(fixed) < len(near):
        choices = ((h, allowed(h)) for h in range(len(near)) if h not in fixed)
        h, options = min(choices, key=lambda pair: (len(pair[1]), pair[0]))
        if not options:
            raise ValueError("No label available")
        fixed[h] = options[0]
    return tuple(fixed[i] for i in range(len(near)))


def sample(book):
    launch, later = book[1:3]
    return bit(launch.reply), tuple(bit(word) for _, word in later.received), bit(later.reply)


def read(samples):
    """The three neighbours occupy fixed slots across the preparations."""
    answers = []
    for mark in range(8):
        if all(
            (sum(a ^ b for j, b in enumerate(arrivals) if not (mark >> j & 1)) & 1)
            == (a ^ after)
            for a, arrivals, after in samples
        ):
            answers.append(tuple(1 + (mark >> j & 1) for j in range(3)))
    if len(answers) != 1:
        raise ValueError("The comparisons do not give a unique reading")
    return answers[0]


def forecast(costs, launch, length):
    """Pool only the three local costs and the reported launch at each home."""
    rows = [launch]
    for t in range(length - 1):
        next_row = 0
        for h, row in enumerate(costs):
            x = rows[max(t-1, 0)] >> h
            for j, cost in row.items():
                indices = (t,) if cost == 1 else range(t-1, -1, -2)
                for k in indices:
                    x ^= (rows[k] >> h) ^ (rows[k] >> j)
            next_row |= (x & 1) << h
        rows.append(next_row)
    return rows


def certify(batch, opening, h, j, wait, cost):
    passive = trial.trace(batch.run(opening, 1 << h), h)
    active = trial.trace(batch.run(opening, 1 << h, (j, wait)), h)
    first = trial.changed(passive, active)
    if first is None:
        assert 2*cost + wait >= len(passive)
        return False
    assert pilot.fit({cost}, first) == {(cost, wait)}
    return True


def collect(level):
    near = trial.neighbours(level)
    names = labels(near)
    launches = [sum((v >> k & 1) << h for h, v in enumerate(names)) for k in range(3)]
    batch = trial.Batch(14713000 + 1000*level, level)
    free = trial.Batch(14711000 if level else 14709000, level)
    repeat = []
    count = Counter()
    for i in range(16):
        books, columns = free.settle()
        opening = sum(bit(b[0].reply) << j for j, b in enumerate(books))
        samples = []
        for launch in launches:
            calibration, _ = batch.settle(opening, launch)
            samples.append([sample(b) for b in calibration])
        costs = [dict(zip(row, read(triple), strict=True))
                 for row, triple in zip(near, zip(*samples, strict=True), strict=True)]
        for h, row in enumerate(costs):
            for j, cost in row.items():
                assert cost == costs[j][h] == 1 + (((opening >> h) ^ (opening >> j)) & 1)
                count["costs"] += 1

        predicted = forecast(costs, columns[0], len(columns))
        assert predicted == columns
        count["products"] += len(near)*(len(columns)-1)
        immediate = [{j: 1 for j in row} for row in near]
        control = forecast(immediate, columns[0], len(columns))
        count["immediate_errors"] += sum(
            (x ^ y).bit_count() for x, y in zip(control, columns, strict=True)
        )
        h = 58 if level else 0
        j = near[h][0]
        visible = certify(batch, opening, h, j, 1 + i % 5 if level else 1, costs[h][j])
        count["identified" if visible else "censored"] += 1
        if level:
            a, b = pilot.PAIRS[i % 4]
            repeat.append([hex(opening), costs[a][b]])

    source = pilot.RECORD if level else trial.RECORD
    existing = json.loads(source.read_text(encoding="utf-8"))
    ref = existing["pilot" if level else "small"]
    assert free.receipt(ref["scores"]) == ref
    return dict(labels=list(names), repeat=repeat, **batch.receipt(count))


def retrospective(repeat):
    """Use only the calibrated cost to resolve each earlier wait."""
    past = trial.Batch(14712000)
    for i, (preparation, cost) in enumerate(repeat):
        a, b = pilot.PAIRS[i % 4]
        for k, (h, j) in enumerate(((a, b), (b, a))):
            wait = 1 + (7*(2*i+k) + 3) % 5
            assert certify(past, int(preparation, 16), h, j, wait, cost)
    ref = json.loads(pilot.RECORD.read_text(encoding="utf-8"))["release"]
    assert past.receipt(ref["scores"]) == ref
    return past.count // 2


if __name__ == "__main__":
    data = [collect(0), collect(1)]
    assert retrospective(data[1]["repeat"]) == 32
    print(json.dumps(data, indent=2))
