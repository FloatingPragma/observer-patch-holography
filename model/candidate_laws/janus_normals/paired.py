"""Two published directions determine which probes tie. Read only the signed pages."""

from math import fsum, hypot, log, sqrt
from multiprocessing import Pool
from pathlib import Path
import json
import sys

from . import trial
from ..janus.split_reader.turn import gram, pair

C = 1/(sqrt((5-sqrt(5))/10) + sqrt((5+sqrt(5))/10))
S = 2/sqrt(5)
HERE = Path(__file__).parent


def series():
    for level in range(2):
        for j, hand in enumerate(trial.HANDS):
            for part in (0, 1):
                yield level, hand, 49700000 + 10000*level + 2000*j + 512*part


def releases(root):
    with Pool(6) as pool:
        for level, hand, first in series():
            data = trial.release(root, pool, level, hand, first, 512, paired=True)
            print(json.dumps(data, separators=(",", ":")), flush=True)


def scores(group, *data):
    h = data[0]["hand"]
    a = gram(group)
    if abs(a) == 1 or any(entry["hand"] != h for entry in data):
        raise ValueError("Check class and hand")
    norm = hypot(a, S/2, h*S*C)
    n = repeats = flips = 0
    sums = [[], [], [], []]
    for entry in data:
        for i, j, k, sign, count in entry["rows"]:
            if i == 6 or (i == 0 and k == 6):
                raise ValueError("Unexpected reversal")
            if i != group:
                continue
            x, y = pair(i, j, k, -sign)
            e, f = x/S, y/S
            along = (a*gram(j)+S*e/2+h*S*C*f)/norm
            for row, value in zip(sums, (gram(j), e, f, along), strict=True):
                if abs(value) > 1+1e-12:
                    raise ValueError("Non-unit projection")
                row.append(count*value)
            n += count
            repeats += count*(k in (0, 6))
            flips += count*(k == 6)
    return dict(n=n, repeats=repeats, flips=flips,
                values=[fsum(row)/n for row in sums]+[flips/repeats],
                widths=[sqrt(2*log(2400)/n)]*4+[sqrt(log(2400)/(2*repeats))],
                targets=[a/3, S/6, h*S*C/3, norm/3, .2])


def compare(rows):
    for (level, hand, first), data in zip(series(), rows, strict=True):
        if (level, hand, first, 512) != tuple(data[k] for k in ("level","hand","first","count")):
            raise ValueError("Wrong arm")
        if sum(row[-1] for row in data["rows"]) != 512*20*4**level:
            raise ValueError("Missing or repeated authors")
    for pos in range(0, len(rows), 2):
        level, h = rows[pos]["level"], rows[pos]["hand"]
        for group in (2, 4):
            observed = scores(group, *rows[pos:pos+2])
            test = scores(group, rows[pos+1])
            train = scores(6-group, rows[pos%6])
            def interval(row):
                return row["values"][2], sqrt(2*log(720)/row["n"])
            yield level, h, group, observed, interval(train), interval(test)


def records():
    return [json.loads(line) for line in (HERE/"paired.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) == 2:
        releases(sys.argv[1])
    else:
        for level, hand, group, result, train, test in compare(records()):
            print(level, hand, group, result["n"], result["repeats"], result["flips"],
                  *(round(x, 6) for x in result["values"] + result["widths"][::4] + list(train+test)))
