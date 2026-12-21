"""Test all five clock forecasts and a cycle of disjoint rate measurements."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.face_clocks import forecast, sample
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
COLUMNS = ["return", "end_ready"] + [
    f"{kind}{h}" for kind in ("Q", "T") for h in forecast.HOMES
]


def panel(rows, arm, sign):
    # All observer comparisons below depend only on delivered journal columns.
    a = np.array([[int(r[2] == "F"), *r[3:]] for r in rows if r[:2] == [arm, sign]])
    data = dict(zip(["F", *sample.COLUMNS[3:]], a.T.astype(float), strict=True))
    assert data["count"].sum() == sample.N
    return data


def average(x, count):
    return np.average(x, weights=count)


def se(influence, count):
    # Influence values for one launch. Repeated rows are independent launches.
    assert abs(average(influence, count)) < 1e-10
    return float(np.sqrt(average(influence**2, count) / (count.sum() - 1)))


def clocks(data, clean=False):
    ok = data["F"] * ((data["veto"] == 0) if clean else 1)
    count = data["count"]
    fraction = average(ok, count)
    means = [float(fraction)]
    errors = [se(ok - fraction, count)]
    for key in ["end6", *COLUMNS[2:]]:
        x = data[key]
        val = average(x, count * ok)
        means.append(float(val))
        errors.append(se(ok * (x - val) / fraction, count))
    return dict(n=int(ok @ count), means=means, errors=errors)


def ratio(data, i, j, start=None):
    """Relative marginal question rates using the next question at 6."""
    count = data["count"].copy()
    if start is not None:
        count *= data["start6"] == start
    ok = data["F"]
    duration = ok * (data["Q6"] + 1)
    span = average(duration, count)

    def rate(h):
        if h == 6:
            return 1, 0
        extra = ok * (data[f"Q{h}"] - data[f"C{h}"])
        presence = data[f"B{h}"]
        other = average(extra, count) / span
        overlap = average(presence, count)
        influence = presence - overlap + (extra - other * duration) / span
        return other + overlap, influence

    x, u = rate(i)
    y, v = rate(j)
    estimate = x / y
    log_se = se(u / x - v / y, count)
    raw = average(ok * data[f"Q{i}"], count) / average(ok * data[f"Q{j}"], count)
    return dict(
        n=int(count.sum()),
        successes=int(ok @ count),
        raw=float(raw),
        rate=float(estimate),
        log_se=log_se,
        interval95=(estimate * np.exp(np.array([-1.96, 1.96]) * log_se)).tolist(),
    )


def cycle(plus, minus):
    # Do not multiply three ratios of the same three estimates.
    edges = [
        ratio(plus, 0, 6, 1),
        ratio(plus, 6, 15, 0),
        ratio(minus, 15, 0),
    ]
    value = float(np.prod([x["rate"] for x in edges]))
    err = np.sqrt(sum(x["log_se"] ** 2 for x in edges))
    return dict(
        edges=edges,
        product=value,
        log_se=float(err),
        interval95=(value * np.exp(np.array([-1.96, 1.96]) * err)).tolist(),
    )


def residual(a, b):
    num = np.subtract(a["means"], b["means"])
    den = np.hypot(a["errors"], b["errors"])
    return (num / den).tolist()


def compare(rows, theory):
    assert same(sample.summarize(rows), json.loads(sample.OUT.read_text()))
    samples = {(a, s): panel(rows, a, s) for a, s in sample.PANELS}
    reports = {}
    for s in (1, -1):
        measured = {}
        for arm in forecast.PLACES:
            data = samples[arm, s]
            report = clocks(data)
            calc = theory["panels"][str(s)][arm]["all"]
            target = [
                calc["outcomes"][0],
                calc["end_ready"],
                *calc["questions"],
                *calc["ticks"],
            ]
            report["residual"] = residual(
                report, dict(means=target, errors=np.zeros(len(target)))
            )
            report["relative"] = [ratio(data, h, 6) for h in forecast.PEERS]
            measured[arm] = report
        filtered = clocks(samples["far", s], clean=True)
        reports[str(s)] = dict(
            **measured,
            filtered=filtered,
            original_difference=residual(measured["near"], measured["far"]),
            filtered_difference=residual(measured["near"], filtered),
        )
    cycles = {arm: cycle(samples[arm, 1], samples[arm, -1]) for arm in forecast.PLACES}
    return dict(
        measures=COLUMNS,
        peers=list(forecast.PEERS),
        by_sign=reports,
        cycles=cycles,
        max_theory_residual=max(
            abs(v)
            for r in reports.values()
            for a in forecast.PLACES
            for v in r[a]["residual"]
        ),
        max_filtered_residual=max(
            abs(v) for r in reports.values() for v in r["filtered_difference"]
        ),
    )


def verify(rows=None):
    data = compare(sample.verify() if rows is None else rows, forecast.verify())
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = compare(sample.verify(), forecast.verify())
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["max_theory_residual"], data["max_filtered_residual"], data["cycles"])
