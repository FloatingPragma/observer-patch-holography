"""Run Janus Turn in the Collider extension. Independently replay delivered books."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from . import law, reader

HERE = Path(__file__).parent
SERIES = [(0, 44150000, 2048), (1, 44160000, 256)]


def canonical(book):
    return json.dumps(book, separators=(",", ":")).encode() + b"\n"


def audit(line, level, seed, hand, flip=-1, route="vote"):
    for order in range(3):
        data = law.record(level, law.settle(level, seed, hand, flip, route, order))
        if canonical(data) != line:
            raise ValueError(f"Different journal at {level=} {seed=} {hand=} {order=}")


def run(kernel, level, start, count, hand, flip=-1, route="vote"):
    args = [level, start, count, hand, flip, route]
    with subprocess.Popen(["node", str(HERE / "batch.mjs"), kernel, *map(str, args)],
                          stdout=subprocess.PIPE) as proc:
        for index, raw in zip(range(count), proc.stdout, strict=True):
            line = raw.rstrip(b"\r\n") + b"\n"
            if index in (0, count-1):
                audit(line, level, start+index, hand, flip, route)
            yield line
        if proc.wait():
            raise ValueError("Collider run failed")


def series(kernel, level, start, count, hand):
    digest = sha256()
    trials = votes = 0
    by_entry = defaultdict(list)
    for line in run(kernel, level, start, count, hand):
        digest.update(line)
        n, v, scores = reader.counts(json.loads(line), level=level)
        trials += n
        votes += v
        for r, xs in scores.items():
            by_entry[r].extend(xs)
    rows = [[r, len(xs), *reader.log_scores(xs)] for r, xs in sorted(by_entry.items())]
    return dict(level=level, first=start, count=count, hand=hand, digest=digest.hexdigest(),
                votes=[trials, votes], entries=rows)


def control(kernel, level):
    def one(hand=1, flip=-1, route="vote"):
        line, = run(kernel, level, 32, 1, hand, flip, route)
        reader.validate(json.loads(line), level)
        return line
    base, twin = one(), one(flip=0)
    left, right = json.loads(base), json.loads(twin)
    delta = []
    for r in range(len(left["books"][0])-1):
        changed = [[], [], [], []]
        for h, (a, b) in enumerate(zip(left["books"], right["books"], strict=True)):
            x, y = a[r][0], b[r][0]
            if x[0] != y[0]:
                changed[0].append(h)
            for i, mask in enumerate((1, 2, 4), 1):
                if any((u ^ v) & mask for u, v in zip(x[1:], y[1:], strict=True)):
                    changed[i].append(h)
        delta.append(changed)
    books = [base, twin, one(route="det"), one(hand=-1, route="det")]
    return dict(level=level, seed=32, digest=[sha256(b).hexdigest() for b in books],
                changes=delta)


def experiment(kernel):
    return dict(controls=[control(kernel, l) for l in (0, 1)],
                runs=[series(kernel, *spec, hand)
                      for spec in SERIES for hand in (1, -1, 2)])


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
