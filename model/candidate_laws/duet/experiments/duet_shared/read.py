"""Read the flight from home reports and score two pre-arrival predictions."""

import argparse
import json
from collections import defaultdict
from math import exp, log, log1p
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight, replay

UPPER = exp((duet.GAMMA - 3) / 16)


def predict(i, homes, before, ballot, visited):
    """Assume a ready holder on a load comparison. Withhold the other answer."""
    if homes[1 - i] in visited:
        return None
    load = before["load"]
    # A recorded ballot for exchange, with enough budget for either split.
    gain = duet.balanced(*load, ballot)[0] - load[0]
    if gain == 0:
        return None
    n, m = (before["reserve2"][k] - 6 for k in (i, 1 - i))
    if min(n, m) < 2 * gain * before["electric"][0] + gain**2:
        return None
    return UPPER * exp(-m / 32), UPPER * exp(-max(0, m - n) / 32)


def pages(rows):
    """Match the two copies by contact. Keep each home's own order only."""
    books = [[] for _ in range(20)]
    ticks = [0] * 20
    for homes, packet, ready, _, _ in rows:
        positions = dict((h, len(books[h])) for h in homes)
        for h, bit in zip(homes, ready, strict=True):
            ticks[h] += bit
            books[h].append((positions, packet, bit, ticks[h]))
    return books


def trace(books):
    holder = 0
    visited = {0}
    cursor = carried = questions = moves = 0
    away = home = launch = destination = None
    forecasts = []
    while carried < flight.STEPS:
        at, packet, ready, tick = books[holder][cursor]
        cursor += 1
        questions += 1
        carried += ready
        if not ready or packet["kind"] != "load":
            continue
        homes = list(at)
        i = homes.index(holder)
        peer = homes[1 - i]
        before = packet["before"]
        assert before["load"][i] != 1 and before["load"][1 - i] == 1
        prediction = predict(i, homes, before, packet["choice"], visited)
        moved = packet["after"]["load"][i] == 1
        if prediction is not None:
            forecasts.append((moves == 0 and peer == 6, *prediction, int(moved)))
        if moved:
            moves += 1
            if moves == 1:
                launch, departure = tick, carried
                destination = peer
            if peer == 0 and away is None:
                away = carried - departure
                home = books[0][at[0]][3] - launch
            holder = peer
            cursor = at[peer] + 1
            visited.add(peer)
    return dict(
        clock13=int(books[13][0][2]),
        questions=questions,
        moves=moves,
        distant=int(bool(visited - {0, 1, 4, 6})),
        first6=int(destination == 6),
        returned=int(away is not None),
        away=away,
        home=home,
        equal_or_more=int(away is not None and away >= home),
        more=int(away is not None and away > home),
        forecasts=forecasts,
    )


def average(values):
    x = np.asarray(values, dtype=float)
    return [float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))]


def score(rows, first6=False):
    """Use one independent contribution per release, including zero offers."""
    totals = []
    for row in rows:
        offers = [o for o in row["forecasts"] if o[0] or not first6]
        totals.append(
            [
                len(offers),
                sum(hit for _, p, q, hit in offers),
                sum(p for _, p, q, hit in offers),
                sum(q for _, p, q, hit in offers),
                sum(
                    log(q / p) if hit else log1p(-q) - log1p(-p)
                    for _, p, q, hit in offers
                ),
            ]
        )
    x = np.array(totals)
    return dict(
        totals=x.sum(axis=0).tolist(),
        duet_error=average(x[:, 1] - x[:, 2]),
        shared_error=average(x[:, 1] - x[:, 3]),
        shared_gain=average(x[:, 4]),
    )


def report(rows):
    fields = (
        "clock13",
        "questions",
        "moves",
        "distant",
        "first6",
        "returned",
        "equal_or_more",
        "more",
    )
    result = {k: average([r[k] for r in rows]) for k in fields}
    result["counts"] = {k: sum(r[k] for r in rows) for k in fields}
    result["receivers"] = score(rows)
    result["first_at_6"] = score(rows, True)
    result["cuts"] = {
        str((sign, hand)): average(
            [r["moves"] for r in rows if (r["sign"], r["hand"]) == (sign, hand)]
        )
        for sign in (-1, 1)
        for hand in ("upper", "mixed")
    }
    return result


def read(directory):
    groups = defaultdict(list)
    for run in replay.manifest(directory):
        records = replay.history(directory, run)
        result = trace(pages(records))
        # Conservative audit of the coupling boundary. Includes any extra
        # records to the first question at 13. Never used to filter a flight.
        limits = sum(
            packet["outcome"] in ("empty_reserve", "insufficient_reserve")
            for _, packet, *_ in records
        )
        groups[run["law"] + "_" + run["profile"]].append(
            dict(
                **result,
                floor=limits,
                sign=run["sign"],
                hand=run["hand"],
                seed=run["seed"]
            )
        )
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    groups = read(args.directory)
    for k, rows in groups.items():
        print(
            k,
            json.dumps(
                dict(n=len(rows), floor=sum(r["floor"] for r in rows), **report(rows)),
                sort_keys=True,
            ),
        )
