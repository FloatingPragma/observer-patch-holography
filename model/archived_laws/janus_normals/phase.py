"""Read the difference of two possible phases from the intermediate request."""

from math import fsum, log, sqrt
from multiprocessing import Pool
import json
from pathlib import Path
import sys

import numpy as np

from . import law, paired, settings, trial

SCALE = 4*law.S/45


def statistic(i, j, q, t):
    p, v, middle, last = law.V[[i,j,q,t]]
    e = (v-(p@v)*p)/law.S
    f = np.cross(v,p)/law.S
    x = complex(middle@e, middle@f)
    y = complex(last@e, last@f)
    return x.conjugate()**2*y


def scores(data):
    counts = data["rows"]
    n = sum(row[-1] for row in counts)
    values = [statistic(*row[:-1])*row[-1] for row in counts]
    measured = complex(fsum(v.real for v in values), fsum(v.imag for v in values))/n
    width = law.S**3*sqrt(2*log(240)/n)
    expected = SCALE*(.25+(data["hand"]*paired.C)**2)
    unequal = max(0, (1-(measured.real+width)/SCALE)/2)
    return n, measured, width, expected, unequal


def records():
    return [json.loads(line) for line in Path(__file__).with_name("phase.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for j, hand in enumerate(trial.HANDS):
                data = settings.release(sys.argv[1], pool, hand, 50000000+4000*j, 3072)
                print(json.dumps(settings.compact(data), separators=(",", ":")), flush=True)
    else:
        print("Equal angles", SCALE)
        for record in records():
            print(record["hand"], *scores(record))
