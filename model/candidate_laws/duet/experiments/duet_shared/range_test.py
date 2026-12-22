"""Which distances predict observer round trips via a designated home?"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import echo, flight, ranging


def via(reports, a):
    """Match events by local order, without using the generator's stop flag."""
    payments = list(echo.ordered(reports, a))
    first = payments[0][0]
    pending = set()
    result = {}
    away = 0
    start = None
    for sent, received in payments:
        if sent.home == a:
            start = sent.faces
        if received.home != a:
            pending.add(received.home)
        else:
            away += received.faces - start
            for b in pending:
                result.setdefault(b, (away, received.faces - first.faces))
            pending.clear()
    assert set(result) == set(range(20)) - {a}
    return result


def visits(reports, a, groups):
    """Fraction of destinations reached before the payer's next receipt."""
    path = [a] + [b.home for _, b in echo.ordered(reports, a)]
    totals = np.zeros(6)
    for i, payer in enumerate(path[:48]):
        back = path.index(payer, i + 1)
        for home in set(path[i + 1 : back]):
            totals[groups[payer, home]] += 1
    return totals[1:] / (48 * np.bincount(groups[a])[1:])


def measures(reports, a, groups):
    read = via(reports, a)
    times = np.array(
        [
            np.mean([read[h] for h in np.flatnonzero(groups[a] == k)], axis=0)
            for k in range(1, 6)
        ]
    )
    hits = visits(reports, a, groups)
    return dict(paused=times[:, 0], continuous=times[:, 1], hit=hits)


def paired(x, distances):
    """Eliminate an arbitrary common offset and speed by endpoint contrasts."""
    d = np.asarray(distances)
    weight = (d[1:-1] - d[0]) / (d[-1] - d[0])
    errors = x[:, 1:-1] - ((1 - weight) * x[:, :1] + weight * x[:, -1:])
    return np.column_stack((errors, errors.mean(axis=1)))


def estimate(x):
    return np.column_stack(
        (x.mean(axis=0), x.std(axis=0, ddof=1) / np.sqrt(len(x)))
    ).tolist()


def analysis(folder, runs, forecast):
    records = []
    for r in runs:
        reports, _ = echo.observed(echo.packet(folder, r))
        records.append(measures(reports, r["origin"], np.array(forecast["shell"])))
    x = {name: np.array([m[name] for m in records]) for name in records[0]}
    result = {name: estimate(v) for name, v in x.items()}
    result["at_home"] = estimate(x["continuous"] - x["paused"])
    for model in ("resistance", "centred", "round"):
        result[model] = estimate(paired(x["paused"], forecast[model]))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("verify", "score"))
    args = parser.parse_args()
    folder = args.directory
    data = json.loads((folder / "manifest.json").read_bytes())
    raw = (folder / "ranges.json").read_bytes()
    assert sha256(raw).hexdigest() == data["pins"][folder.name + "/ranges.json"]
    predictions = json.loads(raw)
    runs = data["runs"]
    assert [(r["law"], r["origin"], r["seed"]) for r in runs] == list(
        ranging.settings()
    )
    assert all(r["arm"] == "cover" for r in runs)
    if args.action == "verify":
        with ProcessPoolExecutor(max_workers=4) as pool:
            print(
                sum(pool.map(partial(echo.replay, folder), runs)),
                "ranging contacts checked",
            )
    else:
        results = {
            name: analysis(
                folder, [r for r in runs if r["law"] == name], predictions[name]
            )
            for name in flight.LAWS
        }
        print(json.dumps(results))
