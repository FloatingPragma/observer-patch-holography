"""Score actual loop radii against the conditional odds and transfer controls."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import i0e, logsumexp

from . import extract, forecast

THRESHOLD = float(np.log(36 / 0.01))


def fair(x, active, missing=()):
    """Mix disjoint schedules. One relative-sign assignment per write."""
    rates = np.r_[1.0, -1.0][:, None] * 2.0 ** (-np.arange(-4, 6))
    z = x[:, None] * rates.ravel()
    term = np.log(2.0) - np.logaddexp(0, -2 * z)
    logs = np.logaddexp(np.log(1 / 16), np.log(15 / 16) + term)
    logs[~active] = 0.0
    if len(missing):
        logs[missing] = np.log(1 / 16)
    products = np.stack([logs[i::3].sum(axis=0) for i in range(3)])
    return float(logsumexp(products) - np.log(products.size))


def radial(r2, p, q):
    """Log density ratio of two squared radii with quadrature variance three."""

    def part(v):
        x = np.sqrt(r2 * v) / 3
        return -v / 6 + np.log(i0e(x)) + x

    return float((part(p) - part(q)).sum())


def separation(r2, p, q):
    w = (p - q) / (36 + 6 * (p + q))
    spread = float(np.sqrt((w * w * (36 + 12 * p)).sum()))
    return dict(
        log_ratio=radial(r2, p, q),
        measured=float((w * (r2 - 6 - (p + q) / 2)).sum()),
        predicted=float((w * (p - q)).sum() / 2),
        sd=spread,
        apart=float((w * (p - q)).sum() / spread) if spread else 0.0,
    )


def score(rates, chosen, band, path, omit, toggles):
    r2 = forecast.power(rates)
    source = chosen[1:-2]
    active = np.any(source != 0, axis=1)
    assert len(active) == len(toggles) == len(r2) - 3
    a, b = toggles[:, 0, 0], toggles[:, 1, 0]
    p, q = toggles[:, 0, 1], toggles[:, 1, 1]
    w = (p - q) / (36 + 6 * (p + q))
    late = r2[3:]
    x = (w * (late - 6 - (p + q) / 2)).sum(axis=(1, 2))
    placebo = (w * (r2[2:-1] - 6 - (a + b) / 2)).sum(axis=(1, 2))
    assert np.all(x[~active] == 0)
    return dict(
        signs=int(np.count_nonzero(source)),
        labels=int(active.sum()),
        lag_one=fair(placebo, active),
        lag_two=fair(x, active),
        unchanged=dict(
            first=float(np.max(abs(a - b))),
            outside=float(np.max(abs(p - q)[band == 2], initial=0)),
            omitted_next=float(np.max(abs(p - path[3:]))),
        ),
        reversal=separation(late, p, q),
        incident=separation(late[band == 0], p[band == 0], q[band == 0]),
        adjacent=separation(late[band == 1], p[band == 1], q[band == 1]),
        cumulative=separation(r2, path, omit),
    )


def history(data):
    source = {name: data[name] for name in ("geom", "contrast", "gains", "chosen")}
    meta = json.loads(str(data["meta"]))
    assert extract.fingerprint(data) == meta["prefix"]
    band = forecast.bands(json.loads(str(data["geom"])), data["chosen"])

    def evaluate(pred):
        return score(data["rates"], data["chosen"], band, **pred)

    base = forecast.predict(**source, method="native")
    result = evaluate(base)
    checks = {}
    for method in ("independent", "spacing"):
        pred = forecast.predict(**source, method=method)
        trial = evaluate(pred)
        checks[method] = dict(
            max_power=float(max(np.max(abs(pred[key] - base[key])) for key in pred)),
            lag_one=trial["lag_one"],
            lag_two=trial["lag_two"],
            reversal=trial["reversal"]["log_ratio"],
            cumulative=trial["cumulative"]["log_ratio"],
        )
    return dict(**meta, **result, sensitivity=checks)


def run(directory, names):
    assert extract.PLAN == sha256((extract.HERE / "PLAN.md").read_bytes()).hexdigest()
    rows = {}
    for name in names:
        with np.load(directory / (name + ".npz"), allow_pickle=False) as data:
            rows[name] = history(dict(data))
        print(name, rows[name], file=sys.stderr, flush=True)
    return dict(plan=extract.PLAN, labels=extract.END, cutoff=THRESHOLD, histories=rows)


if __name__ == "__main__":
    print(
        json.dumps(
            run(Path(sys.argv[1]), sys.argv[2:] or extract.NAMES),
            indent=1,
            allow_nan=False,
        )
    )
