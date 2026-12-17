"""Infer a date from two local detectors and score separate questions."""

import json

import numpy as np

from .. import after
from . import experiment as e
from .transfer import HERE

# 4 * (7 * (2 * 45 + 24) + 4 * 256) independent terminal rates.
LOG = np.log(2*8192/.01)
HALF = np.sqrt(LOG/(2*e.N))+1e-6
CURVE_HALF = np.sqrt(LOG/(2*after.CURVE_N))+1e-6


def choices(early, announced):
    gap = abs(np.asarray(announced)-np.asarray(early)).max(axis=(1, 2))/e.N
    return list(np.flatnonzero(gap <= .025)), gap


def score(row):
    early = [a["early"]["hits"] for a in row["announced"]]
    later = np.array([a["later"]["hits"] for a in row["announced"]])
    seen, missed, matches, wrong = [], [], [], []
    dates, null = [], []
    for batch in row["challenge"]:
        calls, gap = choices(batch["early"]["hits"], early)
        dates.append(calls)
        null.append(choices(batch["marked"]["hits"], early)[0])
        if len(calls) == 1:
            k = calls[0]
            seen.append(gap[k])
            missed.extend(np.delete(gap, k))
            forecast = later[k]
            observed = batch["later"]["hits"]
            matches.extend((abs(forecast-observed)/e.N).ravel())
            wrong.extend((abs(np.delete(later, k, axis=0)-observed)/e.N).max(axis=(1, 2)))
    return dates, null, seen, missed, matches, wrong


def inspect(data):
    right = blank = 0
    early, alternatives, correct, other, fits = [], [], [], [], []
    for group in data["runs"]:
        for row in group:
            dates, null, seen, missed, matches, wrong = score(row)
            right += sum(d == [truth] for d, truth in zip(dates, row["answers"], strict=True))
            blank += sum(not d for d in null)
            early.extend(seen)
            alternatives.extend(missed)
            correct.extend(matches)
            other.extend(wrong)
            for site in row["signal"]["hits"]:
                fits.extend(after.frequency(s) for s in site)
    return dict(dated=right, rejected=blank, maximum=max(early), nearest=min(alternatives),
                tests=len(correct), worst=max(correct), wrong=min(other), fits=np.array(fits))


if __name__ == "__main__":
    print(inspect(json.loads((HERE / "replies.json").read_bytes())))
