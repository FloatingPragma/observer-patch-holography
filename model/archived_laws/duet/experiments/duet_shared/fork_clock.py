"""Forecast the junction under source reversal, from calibration tick pages."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import log, log1p
from pathlib import Path
import sys

from scipy.stats import binomtest

from . import flight, fork_trial as trial

# By probe sign (-,+), number of ways out. A third entry marks a
# competing five-home release for one sign, if present.
# The arrival that completes three consecutive passages in the same
# direction cannot also refund the second passage by continuing forward.
CLASSES = ((1, 1, 0), (2, 1, 0), (1, 2, 0), (2, 2, 0), (2, 1, 1), (1, 2, -1))


def cases(folder):
    data = json.loads((folder / "manifest.json").read_bytes())
    rows = data.pop("runs")
    assert data == json.loads((folder / "inputs.json").read_bytes())
    assert data["pins"] == trial.pins() and data["plan"] == trial.digest(
        folder.parent / "PLAN.md"
    )
    if folder.name == "held":
        assert data["forecast"] == trial.digest(folder.parent / "forecast.json")
    assert [
        (r["law"], r["code"], r["sign"], r["source"], r["seed"]) for r in rows
    ] == list(trial.designs(folder.name))
    return rows


def packet(folder, r):
    raw = gzip.decompress((folder / r["law"] / f"{r['seed']}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == r["sha256"]
    rows = json.loads(raw)
    assert len(rows) == r["booked"] + r["free"]
    return rows


def local_ticks(rows):
    """Home 6 discards everything except its own readiness answers."""
    return tuple(
        bit == "ready"
        for row in rows
        for kind, h, bit, _ in row[6]
        if kind == "readiness" and h == 6
    )


def pages(folder):
    for r in cases(folder):
        bits = local_ticks(packet(folder, r)[r["booked"] :])
        yield r["law"], r["code"], r["sign"], bits


def rates(p, setting, sign):
    k = setting[int(sign == 1)]
    f = 25 * p**3 / 13 if sign == setting[2] else 0
    return (13 / 165) * p * (k + f), [1 / (k + f), (k - 1) / (k + f), f / (k + f)]


def guess(p, totals):
    def score(setting):
        value = 0.0
        for sign, (n, ticks) in totals.items():
            h, _ = rates(p, setting, sign)
            value += n * log(h) + (ticks - n) * log1p(-h)
        return value

    ranked = sorted(((score(c), c) for c in CLASSES), reverse=True)
    return ranked[0][1], ranked[0][0] - ranked[1][0]


def forecast(records):
    first = defaultdict(list)
    by_code = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for law, code, sign, bits in records:
        if not bits or not bits[-1]:
            raise ValueError("Missing terminal tick")
        first[law].append(bits[0])
        by_code[law][code][sign].append(sum(bits))
    result = {}
    for law, groups in by_code.items():
        n = len(first[law])
        successes = sum(first[law])
        p = successes / n
        interval = binomtest(successes, n).proportion_ci(
            confidence_level=0.995, method="exact"
        )
        estimates = {}
        for code, arms in groups.items():
            totals = {s: [len(w), sum(w)] for s, w in arms.items()}
            choice, gap = guess(p, totals)
            answers = {}
            for sign in (-1, 1):
                # Held source reversed. Apply the calibration of the other sign.
                h, probs = rates(p, choice, -sign)
                answers[str(sign)] = dict(
                    odds=probs,
                    ticks=1 / h,
                    returns=sorted(rates(u, choice, -sign)[1][0] for u in interval),
                )
            estimates[code] = dict(
                totals=totals, choice=choice, gap=gap, answers=answers
            )
        result[law] = dict(
            first=[successes, n], p=p, interval=list(interval), groups=estimates
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    base = Path(sys.argv[1])
    folder = base / "calibration"
    summary = dict(
        panels=forecast(pages(folder)),
        sha256=trial.digest(folder / "manifest.json"),
        reader=trial.digest(Path(__file__)),
    )
    with (base / "forecast.json").open("xb") as f:
        f.write(flight.encode(summary))
    print(trial.digest(base / "forecast.json"))
    for law, panel in summary["panels"].items():
        print(law, panel["first"], panel["interval"])
        print(
            [
                (code, d["choice"], round(d["gap"], 2))
                for code, d in panel["groups"].items()
            ]
        )
