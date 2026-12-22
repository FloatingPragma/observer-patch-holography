"""Forecast the other clock before hearing back, including competing exits."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.duet.openwave.second_visit import bracket, sample, visit
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
LABELS = [
    "immediate",
    "waits_6",
    "ready_6",
    "waits_0",
    "ready_0",
    "neither_silent",
    "lost",
]


def forecast(calibration):
    # Infer the two diagonal weights from the first wait, independently of
    # any return. No holds are possible between the two shared contacts.
    d = calibration["readings"]["upper"]
    p = np.array([calibration["readings"][k] for k in ("p0", "p1")])
    mean = 1 - calibration["first"][0]["waits"][1]
    a = (p[1] - mean) / (p[1] - p[0])
    assert 0 < a < 1
    terminal = np.array([a, 1 - a]) * p * (13 * d / 250)
    j = terminal.sum()
    probabilities = [j]
    one = []
    bayes = {}
    for active, rate, free in ((6, p, 85 - 52 * d), (0, d, 85)):
        wait = 85 * (1 - rate) / 250
        ready = free * rate / 250
        total = (terminal / (1 - wait - ready)).sum()
        no_ready = (terminal / (1 - wait)).sum()
        probabilities.extend([no_ready - j, total - no_ready])
        one.extend([(terminal * wait).sum(), (terminal * ready).sum()])
        # Given silent return, zero intervening ticks is the mode in every
        # geometric component. Even using this selection cannot give certainty.
        bayes[str(active)] = dict(
            silent_return=float(total),
            hidden_tick=float(1 - no_ready / total),
            hidden_question=float(1 - j / total),
        )
    probabilities.extend([0.2 - sum(probabilities), 0.8])
    assert min(probabilities) > 0
    factor = 85 / (85 - 52 * d)
    visit.check((one[0] + factor * one[1]) / sum(one[2:]), 1)
    return dict(
        probabilities=list(map(float, probabilities)),
        one=list(map(float, one)),
        factor=float(factor),
        conditional=bayes,
    )


def read(clocks):
    q, r, a, b, refund = clocks.T
    ok = refund == 1
    assert np.all(np.minimum(a[ok], b[ok]) >= 1)
    immediate = ok & (q == 1) & (r == 1)
    counts = [int(immediate.sum())]
    one = []
    for silent, other, ticks in ((q, r, b), (r, q, a)):
        for answer in (ticks == 1, ticks > 1):
            chosen = ok & (silent == 1) & answer
            counts.append(int((chosen & (other > 1)).sum()))
            one.append(int((chosen & (other == 2)).sum()))
    counts.extend([int((ok & (q > 1) & (r > 1)).sum()), int((~ok).sum())])
    assert sum(counts) == len(clocks)
    return dict(counts=counts, one=one)


def compare(one, factor, log_factor_variance=0.0):
    # Influence function for the log ratio of a weighted multinomial
    # numerator and disjoint unweighted denominator.
    w, r, u, v = one
    base = u + v
    ratio = (w + factor * r) / base
    log_se = np.sqrt(
        (w + factor**2 * r) / (w + factor * r) ** 2
        + 1 / base
        + (factor * r / (w + factor * r)) ** 2 * log_factor_variance
    )
    return dict(
        raw=float((w + r) / base),
        adjusted=float(ratio),
        interval95=(ratio * np.exp(np.array([-1.96, 1.96]) * log_se)).tolist(),
    )


def reconstruct(vacancy, survival):
    """Inputs are all counts or fractions. No offer weights are supplied."""
    immediate = vacancy["counts"][0]
    w, r, u, v = vacancy["one"]
    six = (w + r / survival) / immediate
    zero = (u + v) / immediate
    return dict(
        only_6=six,
        only_0=zero,
        shared=1 - six - zero,
        upper=v / (u + v),
        selected_ready_6=r / (r + survival * w),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    model = forecast(json.loads(visit.OUT.read_text())["calibration"])
    records = {}
    original = json.loads(sample.OUT.read_text())
    previous = json.loads(bracket.OUT.read_text())
    rows = []
    for s in (1, -1):
        clocks = np.zeros((sample.N, 5), int)
        first6 = np.full(sample.N, -1, int) if s == 1 else None
        hist, checked = sample.panel(s, clocks=clocks, first6=first6)
        if s == 1:
            eligible = int((first6 >= 0).sum())
            survived = int((first6 == 1).sum())
            assert 0 < survived < eligible
        assert checked == original["audit_settings"][int(s < 0)]
        rows += hist
        used = clocks[clocks[:, 4] == 1, :4]
        assert same(bracket.summarize(used), previous["arms"][str(s)])
        records[str(s)] = read(clocks)
    assert rows == original["rows"]
    counts, one = (
        np.sum([arm[k] for arm in records.values()], axis=0).tolist()
        for k in ("counts", "one")
    )
    n = sum(counts)
    bands = [
        list(map(float, binomtest(k, n).proportion_ci(1 - 0.01 / len(counts))))
        for k in counts
    ]
    covered = [
        bool(lo <= p <= hi)
        for (lo, hi), p in zip(bands, model["probabilities"], strict=True)
    ]
    return dict(
        seed=sample.SEED,
        labels=LABELS,
        forecast=model,
        signs=records,
        transfer=dict(
            eligible=eligible,
            survived=survived,
            survival=survived / eligible,
            recovered=reconstruct(records["-1"], survived / eligible),
            vacancy=compare(
                records["-1"]["one"], eligible / survived, 1 / survived - 1 / eligible
            ),
        ),
        pooled=dict(
            counts=counts,
            one=one,
            ratio=compare(one, model["factor"]),
            simultaneous99=bands,
            covered=covered,
        ),
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result)
