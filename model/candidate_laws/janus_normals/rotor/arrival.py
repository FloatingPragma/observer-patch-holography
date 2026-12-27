"""Arrival control. Only the early read on the two-positive branch changes."""
from contextlib import contextmanager
from functools import partial
from multiprocessing import Pool
from pathlib import Path
import json
import sys

import numpy as np

from . import early, early_trial, loops, measure, positive, service
from .. import law, return_net
from ...janus import network


def respond(own, incoming, origin, q, pole, hand):
    if (len(own) == 1 and incoming is not None
            and own[0].y == 1 and incoming.y == 1):
        return law.reports(return_net.signed(incoming), q, pole, hand, None)
    return service.service(own, incoming, origin, q, pole, hand, align=True)


@contextmanager
def install(root, *, controlled):
    start = positive.install(root) if controlled else service.install(root, align=True)
    with start as script:
        module = script.parent/"service.mjs"
        text = module.read_text()
        line = '  if (k === 1 && mode !== "read") {'
        if text.count(line) != 1:
            raise ValueError("Missing intervention site")
        text = text.replace(line, '  if (k === 1 && mode === "read") return plain(v);\n'+line)
        module.write_text(text)
        yield script


def independent(args, *, controlled):
    level, seed = args
    prepare = positive.prepare if controlled else law.preparation
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=prepare, service=respond)
    if books[0][-1] != books[-1][-1]:
        raise ValueError("Collectors disagree")
    return [seed, network.digest(pages, books),
            [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]]


def launch(root, pool, level, first, count, controlled):
    return measure.verified(root, pool, level, first, count,
                            partial(install, controlled=controlled),
                            partial(independent, controlled=controlled))


def certainties(lines, links, totals, samples):
    for line, book in lines:
        for i, j in links:
            sender, receiver = book[i][0], book[j][0]
            if sender[3] < 0 or receiver[3] < 0:
                continue
            v = loops.signed(sender)
            r = loops.signed(book[j][1])
            totals[0] += 1
            if r in (v, network.opp[v]):
                totals[1] += 1
                totals[2] += int(r != v)
        if samples is not None:
            samples.append(early_trial.readings(book))
        yield line, book


def trial(level, run):
    n, first = 20*4**level, 51600000+level*100000
    tags, axes, train = early_trial.collect(run(first, 2304, False), first, n)
    flags = early_trial.identify(tags, axes)
    frozen = early.links(flags)
    rings = early.circuits(frozen)
    if not rings or any(len(c) != 5 for c in rings):
        raise ValueError("Missing circuit")
    panels = []
    for start, count, control in ((first+2304, 2304, False),
                                  (first+200000, (1024, 4096)[level], True)):
        totals = [0, 0, 0]
        samples = None if control else []
        lines = certainties(run(start, count, control), frozen, totals, samples)
        record = loops.count_panel(lines, level, rings, start, count, control)
        if not control:
            tags, axes = zip(*samples)
            forecasts = early_trial.forecast(frozen, np.array(tags), np.array(axes))
            test = record["digest"]
        record["repeat"] = totals
        panels.append(record)
    near = network.levels()[level][0].across.tolist()
    actual = [(i, j) for j in range(n) if (i := return_net.route(near, j)) is not None]
    if actual != frozen:
        raise ValueError("Wrong link or missed input")
    return dict(homes=n, first=first, count=2304, identification=train,
                held_out=test, flags=flags, forecast=forecasts, panels=panels)


def lower(row):
    """Mean fraction until the joint turn starts, counting travel and waiting."""
    _, _, high = loops.estimate(row["early"])
    _, low, _ = loops.estimate(row["late"])
    if high < 0 or low > 1:
        raise ValueError("Incompatible phase bounds")
    if low <= 0:
        return 0., 0.
    return tuple(max(0., 1-k*high/low) for k in (1, 5))


def records():
    path = Path(__file__).with_name("arrival.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for index in (0, 1):
                obs = trial(index, partial(launch, sys.argv[1], pool, index))
                print(json.dumps(obs, separators=(",", ":")), flush=True)
    else:
        for row in records():
            for record in row["panels"]:
                print(record["first"], loops.estimate(record["early"]),
                      loops.estimate(record["late"]), lower(record))
