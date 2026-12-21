"""Two tests valid for changing hand states. Read only the kind of each tick."""

from collections import defaultdict
import json
from math import exp, log, log1p, sqrt
from pathlib import Path
import sys

from . import flight, fork_clock, fork_native as native, fork_read

LOW, HIGH = exp(-3 / 16), exp((sqrt(5) - 3) / 32)
LIMIT = log(6400)


def marks(rows):
    return tuple(
        r[0] for r in rows if any(x[:3] == ["readiness", 6, "ready"] for x in r[6])
    )


def classify(pages):
    """Use no release label or other home's answer in these two tests."""
    if not all(bits and bits[-1] in ("load", "face") for bits in pages):
        raise ValueError("Missing or invalid end tick")
    n = sum(page.count("load") for page in pages)
    m = sum(page.count("face") for page in pages)
    y = sum(page[-1] == "load" for page in pages)
    a, b = HIGH / 6, LOW / 3
    odds = y * log(b / a) + (n - y) * log((1 - b) / (1 - a))
    k = 2 if odds >= LIMIT else 1 if odds <= -LIMIT else None
    against = -m * log1p(-(LOW**4) / 3) if y == len(pages) else None
    f = 1 if against is None else 0 if against >= LIMIT else None
    return dict(
        load=[y, n],
        face=[len(pages) - y, m],
        log_two=odds,
        log_no_face=against,
        estimate=[k, f],
    )


def returns(k, f):
    return [
        LOW / (LOW + (k - 1) * HIGH + 25 * f * HIGH**4 / 13),
        HIGH / (HIGH + (k - 1) * LOW + 25 * f * LOW**4 / 13),
    ]


def cases(root):
    folder = root / "native"
    data = json.loads((folder / "manifest.json").read_bytes())
    rows = data.pop("runs")
    assert (
        data == json.loads((folder / "inputs.json").read_bytes()) == native.inputs(root)
    )
    assert [
        (r["law"], r["code"], r["sign"], r["source"], r["seed"]) for r in rows
    ] == list(native.designs())
    return rows


def compare(root):
    grouped = defaultdict(list)
    paths = {}
    home = defaultdict(int)
    for r in cases(root):
        raw = fork_clock.packet(root / "native", r)[r["booked"] :]
        key = r["law"], r["code"], r["sign"]
        grouped[key].append(marks(raw))
        assert paths.setdefault(key, tuple(r["route"])) == tuple(r["route"])
        home[key] += int(raw[-1][0] == "load" and 0 in raw[-1][3])
    forecast = json.loads((root / "forecast.json").read_bytes())["panels"]
    results = {law: {} for law in flight.LAWS}
    for key, pages in grouped.items():
        law, code, sign = key
        decision = classify(pages)
        actual = list(fork_read.shape(paths[key], -sign))
        item = forecast[law]["groups"][code]["answers"][str(sign)]
        probs = item["odds"]
        prediction = [1 + int(probs[1] > 0), int(probs[2] > 0)]
        interval = returns(*prediction)
        point = [probs[0]] * 2
        n = len(pages)
        y = home[key]
        results[law][f"{code}{sign:+}"] = dict(
            **decision,
            actual=actual,
            forecast=prediction,
            interval=interval,
            returned=y,
            n=n,
            pvalue=fork_read.exact_tail(y, n, interval),
            upper_pvalue=fork_read.exact_tail(y, n, point),
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(json.dumps(compare(Path(sys.argv[1]))))
