"""Read ordered Janus comparisons and resolve the two signs of each probe axis."""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

HERE = Path(__file__).parent
TABLE = json.loads((HERE / "forecast.json").read_text())["table"]
FIRST, COUNT = 44091000, 1024
LABELS = range(12)
AXES = (0, 1, 4, 5, 8, 9)
OPPOSITES = tuple(TABLE[a].index(6) for a in AXES)
POLES = dict(zip(AXES, OPPOSITES, strict=True))
PAIRS = [(i, j) for i in LABELS for j in LABELS]
FAMILY = 3*len(PAIRS) + 2*2*len(AXES)*len(LABELS) + 2 + len(LABELS)
FACTOR = 2*log(40*FAMILY)
ON = sqrt(5)/(sqrt(5)+5)
OFF = 1/(sqrt(5)+5)


def native(seed):
    """Audit the endpoints only. No private opening enters the reader."""
    from .. import law, network

    pages, logs, _, _ = law.run(1, law.opening(80, seed))
    if logs[0][-1] != logs[79][-1]:
        raise ValueError("Different endpoint books")
    obs = [[[p.q, p.w, p.x, p.y] for p in logs[0][-1][i][0]] for i in range(80)]
    return network.digest(pages, logs), obs


def transition(triple):
    if len(triple) != 3:
        raise ValueError("Expected three pages")
    for q, w, x, y in triple:
        if (any(type(z) is not int for z in (q, w, x, y)) or q not in LABELS
                or abs(x) != 1 or abs(y) != 1 or x*y != w):
            raise ValueError("Invalid signed page")
    _, (i, previous, _, _), (j, current, x, y) = triple
    return (i, j), (1, previous*current, previous*x, y)


def read(lines):
    counts = dict.fromkeys(PAIRS, (0, 0, 0, 0))
    digest = sha256()
    for seed, line in zip(range(FIRST, FIRST+COUNT), lines, strict=True):
        index, signature, book = json.loads(line)
        if index != seed or len(book) != 80 or len(bytes.fromhex(signature)) != 32:
            raise ValueError(f"Unexpected book {seed}")
        if seed in (FIRST, FIRST+COUNT-1) and (signature, book) != native(seed):
            raise ValueError(f"Bad replay of book {seed}")
        digest.update(line.rstrip(b"\r\n") + b"\n")
        for triple in book:
            key, row = transition(triple)
            counts[key] = tuple(x+y for x, y in zip(counts[key], row, strict=True))
    if any(n == 0 for n, *_ in counts.values()):
        raise ValueError("Missing ordered pair")
    return dict(digest=digest.hexdigest(), rows=[[i, j, *counts[i, j]] for i, j in PAIRS])


class Reading(NamedTuple):
    mean: float
    width: float
    expected: float
    alternative: float | None = None

    def covers(self, value):
        return abs(self.mean-value) <= self.width


def sign(i, j):
    return 1 if TABLE[i][j] < 3 else -1


def readings(rows):
    """Yield the complete prespecified family. Keep the two panels separate."""
    if [(i, j) for i, j, *_ in rows] != PAIRS:
        raise ValueError("Expected each ordered pair exactly once")
    cells = {(i, j): (n, r, b, y) for i, j, n, r, b, y in rows}
    for (i, j), (n, r, b, y) in cells.items():
        if n <= 0:
            raise ValueError("Missing ordered pair")
        predicted = sign(i, j) * (1 if TABLE[i][j] in (0, 6) else 1/sqrt(5))
        width = sqrt(FACTOR/n)
        yield ("R", i, j), Reading(r/n, width, predicted)
        yield ("B", i, j), Reading(b/n, width, 0)
        yield ("Y", i, j), Reading(y/n, width, 0)

    for j in LABELS:
        for orientation, panel in ((1, AXES), (-1, OPPOSITES)):
            # H inverse has entries of absolute value 1/4.
            width = sqrt(FACTOR*sum(1/cells[i, j][0] for i in panel)/16)
            for k in AXES:
                total = imbalance = 0
                for a, i in zip(AXES, panel, strict=True):
                    n, r, b, _ = cells[i, j]
                    weight = orientation*(sign(k, a)-2*(k == a))/(4*n)
                    total += weight*r
                    imbalance += weight*b
                expected = ON if j in (k, POLES[k]) else OFF
                yield ("p", orientation, j, k), Reading(sign(j, k)*total, width, expected)
                yield ("d", orientation, j, k), Reading(imbalance, width, 0)

        n = sum(cells[i, j][0] for i in LABELS)
        total = sum(cells[i, j][3] for i in LABELS)
        yield ("pole", j), Reading(total/n, sqrt(FACTOR/n), 0, ON)

    for a, b, shift in ((5, 8, 1/5), (8, 5, -1/5)):
        size = contrast = 0
        for i in (a, POLES[a]):
            for j in (b, POLES[b]):
                n, r, _, _ = cells[i, j]
                size += n
                contrast += r if (i == a) == (j == b) else -r
        expected = sign(a, b)/sqrt(5)
        yield ("order", a, b), Reading(contrast/size, sqrt(FACTOR/size),
                                       expected, expected+shift)


if __name__ == "__main__":
    if sys.argv[1:] == ["--report"]:
        data = json.loads((HERE / "directed.json").read_text())
        for key, result in readings(data["rows"]):
            print(*key, result)
    elif len(sys.argv) == 1:
        print(json.dumps(read(sys.stdin.buffer), sort_keys=True))
    else:
        raise SystemExit("Supply full books on stdin or use --report")
