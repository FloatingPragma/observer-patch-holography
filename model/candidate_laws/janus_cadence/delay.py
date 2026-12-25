"""One sender's reply shapes, with any positive turnaround hidden."""

from collections import Counter
import json
from pathlib import Path
from random import Random

from . import trial

RECORD = Path(__file__).with_name("delay.json")
SHAPES = {1: "110011", 2: "110110"}


def read(baseline, response):
    """Use at most the first four differences from onset. Return every fit."""
    start = trial.changed(baseline, response)
    if start is None:
        raise ValueError("No visible return")
    prefix = "".join(str(int(a != b)) for a, b in zip(
        baseline[start:start+4], response[start:start+4], strict=True
    ))
    return {
        (cost, start - 2*cost)
        for cost, shape in SHAPES.items()
        if start > 2*cost and shape.startswith(prefix)
    }


def collect():
    batch = trial.Batch(14710000)
    samples = []
    for h, peer in ((20, 23), (23, 20)):
        launch = 1 << h
        baseline = trial.trace(batch.run(trial.A, launch), h)
        for onset in range(5, 9):
            for mark, cost in ((trial.A, 2), (trial.B, 1)):
                wait = onset - 2*cost
                trace = trial.trace(batch.run(mark, launch, (peer, wait)), h)
                samples.append((baseline, trace, cost, wait))
    Random(14710000).shuffle(samples)
    scores = Counter()
    for baseline, trace, cost, wait in samples:
        choices = read(baseline, trace)
        onset = 2*cost + wait
        assert trial.changed(baseline, trace) == onset
        if onset == 8:
            assert choices == {(1, 6), (2, 4)}
            scores["unresolved"] += 1
            continue
        assert choices == {(cost, wait)}
        scores["identified"] += 1
        ((inferred, _),) = choices
        for offset in range(4, len(trace) - onset):
            expected = SHAPES[inferred][offset]
            assert int(expected) == (baseline[onset+offset] != trace[onset+offset])
            scores["later_bits"] += 1
    return batch.receipt(scores)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
