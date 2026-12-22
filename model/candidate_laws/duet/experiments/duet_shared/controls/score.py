"""Can a sender hear an independently selected delay without the route?"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .. import echo
from ..echo_clocks import FACE, HOLDER, RHO, summarize
from .delay import DEADLINE, LOCK, NAME, REQUESTS


class Audit:
    """Check withheld payments against the local clock at the last receipt."""

    def __init__(self, seed):
        self.streams = [np.random.default_rng([seed, h, 91]) for h in range(20)]
        self.open_at = 0
        self.ends = {}

    def held(self, load_count):
        return load_count < self.open_at

    def verify(self, bit, action, clocks, moves, last):
        if action == "transferred":
            out, into = moves[-1]
            assert bit == self.streams[into.home].integers(2)
            self.open_at = into.loads + bit * LOCK
            self.ends.pop(into.home, None)
            if len(moves) <= REQUESTS:
                assert out.home not in self.ends or self.ends[out.home] <= out.faces
                self.ends[out.home] = out.faces + DEADLINE
        else:
            assert bit is None
        if len(moves) >= REQUESTS:
            assert last == all(clocks[h, 2] >= end for h, end in self.ends.items())
        else:
            assert not last


def verify(directory, run):
    return echo.replay(directory, run, Audit(run["seed"]))


def decode(page):
    """Just this home's face ticks and incoming or outgoing payment stamps."""
    elapsed = 0
    pending = None
    for bit, delta, tick in page:
        elapsed += bit
        if pending is not None and (delta == 1 or elapsed >= DEADLINE):
            yield pending, int(elapsed >= DEADLINE)
            pending = None
        if delta == -1:
            assert pending is None
            pending = tick
            elapsed = 0


def score(rows, origin, seed, forecasts):
    reports, _ = echo.observed(rows)
    paid = list(echo.ordered(reports, origin))[:REQUESTS]
    # Build sender pages and seal answers before comparing private bits.
    pages = [[] for _ in range(20)]
    ticks = [0] * 20
    for kind, _, _, homes, ready, _, before, after, _, _ in rows:
        for i, h in enumerate(homes):
            ticks[h] += ready[i]
            pages[h].append(
                (int(kind == "face" and ready[i]), after[i] - before[i], ticks[h])
            )
    guesses = [dict(decode(page)) for page in pages]
    calls = [guesses[a.home][a.tick] for a, b in paid]
    # The independent truth tape and topology enter only after decoding.
    truth = [r[9] for r in rows if r[9] is not None][:REQUESTS]
    assert len(truth) == len(calls) == REQUESTS
    unused = np.random.default_rng([seed, 744]).integers(2, size=REQUESTS)
    summary = Counter()
    for i, ((a, b), bit, answer) in enumerate(zip(paid, truth, calls, strict=True)):
        predicted = forecasts[str(a.home)][str(b.home)][bit]
        summary[f"n{bit}"] += 1
        summary[f"early{bit}"] += 1 - answer
        summary[f"expected{bit}"] += predicted
        summary["correct"] += int(answer == bit)
        summary["null"] += int(answer == unused[i])

    # The following timing check requires the later shared records.
    completed = []
    for i, (start, _) in enumerate(paid):
        wait = locked = 0
        for j in range(i + 1, REQUESTS):
            dwell = paid[j][0].loads - paid[j - 1][1].loads
            fixed = truth[j - 1] * LOCK
            assert dwell >= fixed
            wait += dwell + 1
            locked += fixed
            end = paid[j][1]
            if end.home == start.home:
                f = end.faces - start.faces
                assert calls[i] == int(f >= DEADLINE)
                pred = RHO * (wait - locked) + (FACE / HOLDER) * locked
                completed.append(
                    dict(
                        direct=int(j == i + 1),
                        ticks=f,
                        fixed=locked,
                        residual=f - pred,
                        passive=f - RHO * wait,
                    )
                )
                break
    return summary, completed


def arm_estimate(stats, key, denominator=None):
    weights = np.array([r[denominator] if denominator else REQUESTS for r, _ in stats])
    values = np.array([r[key] for r, _ in stats])
    mean = values.sum() / weights.sum()
    se = (values - mean * weights).std(ddof=1) * sqrt(len(stats)) / weights.sum()
    return [float(mean), float(se)]


def summarize_study(stats):
    output = dict(counts=dict(sum((s for s, _ in stats), Counter())))
    for key in ("correct", "null", "early0", "early1"):
        output[key] = arm_estimate(
            stats, key, ("n" + key[-1]) if key.startswith("early") else None
        )
    for name in ("direct", "longer", "all"):
        intervals = [
            [t for t in trips if name == "all" or t["direct"] == (name == "direct")]
            for _, trips in stats
        ]
        totals = [
            {
                key: sum(t[key] for t in part)
                for key in ("residual", "passive", "ticks", "fixed")
            }
            for part in intervals
        ]
        output[name] = summarize([len(part) for part in intervals], totals, 0.0)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("verify", "score"))
    args = parser.parse_args()
    folder = args.directory
    runs = json.loads((folder / "manifest.json").read_bytes())["runs"]
    assert [(r["seed"], r["law"], r["origin"]) for r in runs] == [
        (s, NAME, (0, 13)[s % 2]) for s in range(261005000, 261005064)
    ]
    if args.action == "verify":
        with ProcessPoolExecutor(max_workers=4) as pool:
            print(
                sum(pool.map(partial(verify, folder), runs)),
                "controlled contacts checked",
            )
    else:
        forecasts = json.loads((folder / "forecast.json").read_bytes())
        stats = [
            score(echo.packet(folder, r), r["origin"], r["seed"], forecasts)
            for r in runs
        ]
        print(json.dumps(summarize_study(stats)))
