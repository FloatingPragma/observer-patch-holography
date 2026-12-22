"""Predict the other station's interval without its start time or identity labels."""

import json
import numpy as np
from scipy.special import logsumexp
from scipy.stats import binom
from . import interval_runs as source, mail, runs

P = (-1, 0, 1)
DURATIONS = range(94, 99)


def sender(words, site):
    changes = (words // 3 % 3 - words // 27).sum(1) * (1 if site == 1 else -1)
    hits = np.flatnonzero(changes == 1) + 1
    a, b = int(hits[0]), int(hits[4])
    if a - 5 not in P or b - a not in (95, 97):
        raise ValueError("incorrect local message")
    timing = (a - 5, b - 101)
    np.testing.assert_array_equal(changes, mail.schedule(timing))
    return timing


def decide(site, own, trace):
    templates = np.stack(
        [mail.prediction(site, own, (p, p + d - 96)) for d in DURATIONS for p in P]
    ).reshape(5, 3, *trace.shape)
    errors = (templates - trace) ** 2
    early = -np.sum(errors[:, :, :64], axis=(2, 3)) / 6
    np.testing.assert_array_equal(early[0], early[-1])
    scores = -np.sum(errors, axis=(2, 3)) / 6
    mix = logsumexp(scores, axis=1) - np.log(3)
    return dict(
        choice=97 if mix[3] > mix[1] else 95,
        start=4 + int(np.argmax(logsumexp(scores[[1, 3]], axis=0))),
        difference=float(mix[3] - mix[1]),
        early=float(logsumexp(early[3]) - logsumexp(early[1])),
        fits=mix.tolist(),
    )


def summary(rows, site):
    values = [r[str(site)] for r in rows]
    right = sum(r["choice"] == r["actual"] for r in values)
    strata = {}
    for name, panel in (
        ("blank", [r for r in rows if not r["q"]]),
        ("energized", [r for r in rows if r["q"]]),
    ):
        gain = []
        for row in panel:
            x = row[str(site)]
            k = x["actual"] - 94
            gain.append([x["fits"][k] - x["fits"][j] for j in (k - 1, k + 1, 2)])
        strata[name] = dict(
            count=len(panel),
            gain=np.sum(gain, axis=0).tolist(),
            wins=np.sum(np.array(gain) > 0, axis=0).tolist(),
        )
    return dict(
        correct=right,
        tail=float(binom.sf(right - 1, len(rows), 0.5)),
        short_count=sum(x["actual"] == 95 for x in values),
        phase=sum(x["start"] == x["onset"] for x in values),
        by_q=[
            sum(
                r[str(site)]["choice"] == r[str(site)]["actual"]
                for r in rows
                if r["q"] == q
            )
            for q in runs.POL
        ],
        comparison=strata,
    )


def report():
    rows = []
    count = 0
    for (key, n, q), (name, (i, t, h)) in zip(
        source.cases(), source.load(), strict=True
    ):
        if name != key:
            raise ValueError("wrong receipt")
        w = mail.front._words(i)
        decoded = {}
        own = {}
        for site in mail.HOMES:
            own[site] = sender(w[: mail.END, site], site)
            decoded[str(site)] = decide(site, own[site], mail.local(t, site))
        mail.audit(i, t, w, source.program(n), q)
        for site in mail.HOMES:
            p, z = own[12 - site]
            decoded[str(site)].update(actual=96 + z - p, onset=5 + p)
        count += len(h)
        rows.append(dict(name=name, q=q, **decoded))
    return dict(
        receipt=mail.packet.digest(source.BOOK),
        arms=len(rows),
        writes=count,
        seals=20 * len(rows),
        by_site={str(site): summary(rows, site) for site in mail.HOMES},
        both=sum(
            all(x[str(site)]["choice"] == x[str(site)]["actual"] for site in mail.HOMES)
            for x in rows
        ),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
