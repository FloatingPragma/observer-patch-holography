"""Check the first contact experiment and compare the withheld transfers."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import blind, candidate, flight, replay


def check(events, name, high, seed):
    sign = (seed % 2) * 2 - 1
    law = duet.ExponentialRepair(
        [1 + sign] + 19 * [1], *flight.layout(), readiness=False
    )
    law.reserve2.fill(18)
    law.reserve2[[1, 15]] = 20
    law.reserve2[6] = 7 + 5 * int(high)
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    p0, p1, p2 = (exp(-3 / 16), exp(-0.5 / 16), exp((duet.GAMMA - 3) / 16))
    law.hands[6] = np.eye(5)[0]
    if high:
        law.hands[6] = [
            sqrt((p2 - p1) / (p2 - p0)),
            0,
            0,
            0,
            sqrt((p1 - p0) / (p2 - p0)),
        ]
    rows = []
    for homes, record, replies in events:
        m = len(homes)
        assert [x[:2] for x in replies[:m]] == [[h, "readiness"] for h in homes]
        assert all(t[2] in ("ready", "wait") for t in replies[:m])
        rows.append(
            (
                homes,
                record,
                [t[2] == "ready" for t in replies[:m]],
                [t[3] for t in replies[:m]],
                [t[:3] for t in replies[m:]],
            )
        )
    for j, (homes, _) in enumerate(
        replay.decisions(law, name == candidate.NAME, seed, rows)
    ):
        assert bool(set(homes) & {0, 6}) == (j == len(events) - 1)


def batches(directory):
    manifest = json.loads((directory / "manifest.json").read_bytes())["batches"]
    assert [(r["law"], r["high"], r["start"]) for r in manifest] == list(
        blind.batches()
    )
    return [(directory, r) for r in manifest]


def block(args):
    directory, r = args
    name, high, start = r["law"], r["high"], r["start"]
    raw = gzip.decompress((directory / name / f"{start}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == r["sha256"]
    rows = json.loads(raw)
    assert len(rows) == blind.BLOCK and sum(map(len, rows)) == r["contacts"]
    return rows


def verify(args):
    _, r = args
    for i, events in enumerate(block(args)):
        check(events, r["law"], r["high"], r["start"] + i)
    return r["contacts"]


def clock(hist):
    total = sum(hist.values())
    x = hist[1, 0] + hist[1, 1]
    y = hist[0, 1] + hist[1, 1]
    p, r = x / total, hist[1, 1] / y
    # Cov(p,r) = r(1-r)/total to first order. Do not count
    # the subset with a ready reference as an independent sample.
    var_log = (1 - p) / x + (1 - r) / (r * y) - 2 * (1 - r) / x
    return dict(
        n=total,
        ready=x,
        reference=y,
        both=hist[1, 1],
        p=p,
        r=r,
        var_p=p * (1 - p) / total,
        var_r=r * (1 - r) / y,
        a=p / r,
        var_log=max(0.0, var_log),
    )


def prediction(left, right):
    x, y = clock(left), clock(right)
    first, second = y["r"], y["p"] / x["a"]
    err1 = sqrt(y["var_r"])
    err2 = sqrt(y["var_p"] / x["a"] ** 2 + second**2 * x["var_log"])
    # Simultaneous normal bounds. At a tie, choosing one branch's
    # standard error after taking the minimum would be misleading.
    band = [min(first + z * err1, second + z * err2) for z in (-2.242, 2.242)]
    return dict(
        sender=x,
        receiver=y,
        conditional=min(first, second),
        band=band,
        per_offer=x["p"] * min(first, second),
    )


def collect(directory, motion):
    panels = defaultdict(lambda: defaultdict(Counter))
    for item in batches(directory):
        _, record = item
        records = panels[record["law"], record["high"]]
        for events in block(item):
            terminal = set(events[-1][0])
            if ({0, 6} <= terminal) != motion:
                continue
            key, x, y = blind.observation(events)
            records[key][x, y] += 1
    return panels


def train(directory):
    panels = collect(directory, False)
    estimates = {}
    for name in flight.LAWS:
        low, high = [
            prediction(panels[name, b]["0"], panels[name, b]["6"])
            for b in (False, True)
        ]
        a, b = low["receiver"], high["receiver"]
        estimates[name] = dict(
            low=low,
            high=high,
            difference=32 * log(a["a"] / b["a"]),
            se=32 * sqrt(a["var_log"] + b["var_log"]),
        )
    return estimates


def score(directory, estimates):
    panels = collect(directory, True)
    result = {}
    for (name, high), panel in panels.items():
        key = "high" if high else "low"
        pred = estimates[name][key]
        hist = panel["motion"]
        assert hist[0, 1] == 0
        n = hist[1, 0] + hist[1, 1]
        m = hist[1, 1]
        total = sum(hist.values())
        result[name + "_" + key] = dict(
            offers=total,
            ready=n,
            moves=m,
            observed=m / n,
            observed_se=sqrt(m / n * (1 - m / n) / n),
            offer_rate=m / total,
            forecast=pred["conditional"],
            band=pred["band"],
            independent=pred["receiver"]["p"],
            offer_forecast=pred["per_offer"],
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("operation", choices=["verify", "train", "score"])
    args = parser.parse_args()
    file = args.directory / "predictions.json"
    if args.operation == "verify":
        with ProcessPoolExecutor(max_workers=4) as pool:
            print(sum(pool.map(verify, batches(args.directory))), "contacts checked")
    elif args.operation == "train":
        raw = flight.encode(train(args.directory))
        with file.open("xb") as target:
            target.write(raw)
        print(sha256(raw).hexdigest())
    else:
        print(
            json.dumps(score(args.directory, json.loads(file.read_bytes())), indent=2)
        )
