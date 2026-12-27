"""Run the frozen Janus Scatter comparison on complete two-chart journals."""

from hashlib import sha256
import json
from math import fsum
from multiprocessing import Pool
from pathlib import Path
import subprocess
import sys

from ..janus_turn import reader as turn
from ..janus_turn.trial import canonical
from . import law, reader, returns

HERE = Path(__file__).parent
SERIES = [(0, 44190000, 8192), (1, 44200000, 2048)]


def check(line, level, seed, rule, mark):
    for order in range(3):
        books = law.settle(level, seed, rule, mark, order)
        if canonical(law.turn.record(level, books)) != line:
            raise ValueError(f"Different journal at {level=} {seed=} {rule=} {mark=} {order=}")


def run(kernel, level, first, count, rule, mark=-2):
    args = [level, first, count, mark]
    command = ["node", str(HERE / "collider.mjs"), kernel, rule, *map(str, args)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as proc:
        for i, raw in zip(range(count), proc.stdout, strict=True):
            line = raw.rstrip(b"\r\n") + b"\n"
            if i in (0, count-1):
                check(line, level, first+i, rule, mark)
            data = json.loads(line)
            turn.validate(data, level)
            yield line, data
        if proc.wait():
            raise ValueError("Collider run failed")


def marked(kernel, mark):
    (line, data), = run(kernel, 1, 32, 1, "scatter", mark)
    path = []
    for r, _, incoming, _ in reader.audit(data, "scatter"):
        path.append([[h, i] for h, row in enumerate(incoming)
                     for i in range(3) if row[i] < 0])
    return dict(mark=mark, path=path, digest=sha256(line).hexdigest())


def series(kernel, level, first, count, rule):
    digest = sha256()
    classes = returns.table(level)
    keys = sorted({(r, v) for (_, _, _, r), v in classes.items()})
    groups = {key: i for i, key in enumerate(keys)}
    by_slot = {k: groups[k[3], v] for k, v in classes.items()}
    totals = [[0, 0] for _ in keys]
    scores = []
    errors = 0
    for line, data in run(kernel, level, first, count, rule):
        digest.update(line)
        scores.extend(reader.final_scores(data))
        for r, opening, incoming, distance in reader.audit(data, rule):
            if r == 1:
                errors += distance
            if r > 6:
                continue
            for h, row in enumerate(incoming):
                for i, start in enumerate(opening[h]):
                    for j, end in enumerate(row):
                        cell = totals[by_slot[h, i, j, r]]
                        cell[0] += 1
                        cell[1] += start*end

    rows = [[r, str(v), *cell] for (r, v), cell in zip(keys, totals, strict=True)]
    return dict(rule=rule, level=level, first=first, count=count, digest=digest.hexdigest(),
                inverse_errors=errors, returns=rows, trials=len(scores),
                scores=[fsum(column) for column in zip(*scores, strict=True)])


def experiment(kernel, jobs):
    tasks = [(kernel, *spec, rule) for spec in SERIES for rule in reader.RULES]
    controls = [marked(kernel, mark) for mark in (-1, 0, 1)]
    with Pool(jobs) as pool:
        return dict(controls=controls, runs=pool.starmap(series, tasks))


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2),
                     indent=2))
