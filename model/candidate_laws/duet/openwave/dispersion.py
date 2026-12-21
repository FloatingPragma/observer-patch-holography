"""Conditional signal tests on the single-surplus Duet archive. See DISPERSION.md."""

from bisect import bisect
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..receipts import same
from .row_04 import pulse

RECEIPT = Path(__file__).with_suffix(".json")
SCALES = [3 - sqrt(5), 2, 3, 5, 3 + sqrt(5)]
LAGS = (4, 8, 12, 16)
P = exp(-(3 - d.GAMMA) / 16)
Q = P * exp(-1 / 32)


def readings(reports):
    """Join just the home clocks and paid contacts. No execution-order time."""
    tapes = [[] for _ in range(20)]
    payments = [[] for _ in tapes]
    empty = []
    for paid, homes, before, ticks, ready in reversed(reports):
        if paid:
            i = before.index(7)
            payments[homes[i]].append((ticks[i], homes[1 - i], ticks[1 - i]))
        else:
            if 7 not in before:
                empty.extend(ready)
            for j, h in enumerate(homes):
                if ready[j]:
                    tapes[h].append((ticks[j], before[j] == 7))
    marked = []
    for tape, outgoing in zip(tapes, payments, strict=True):
        tape.sort()
        assert len({t for t, _ in tape}) == len(tape)
        outgoing.sort(reverse=True)
        marked.append([t for t, present in tape if present])
    h = arrival = 0
    path, legs = [], []
    while payments[h]:
        t, j, u = payments[h].pop()
        assert t > arrival
        count = bisect(marked[h], t) - bisect(marked[h], arrival)
        path.extend([h] * count)
        legs.append((h, j))
        h, arrival = j, u
    assert h == 0 and not any(payments) and len(legs) == 103
    assert len(path) == sum(map(len, marked)) == 1702
    calibration = dict(ready=sum(empty), total=len(empty), p=sum(empty) / len(empty))
    return tapes, np.asarray(path), legs, calibration


def fixed(tapes, L):
    # A fixed observer's own load-ready mark is less likely when occupied.
    hazard = 0.065 * np.diag([Q] + [P] * 19)
    k = np.linalg.solve(hazard + (P * Q / 600) * L, hazard)
    np.testing.assert_allclose(hazard @ k, k.T @ hazard, atol=1e-12, rtol=0)
    assert np.linalg.eigvalsh(hazard @ k).min() > 0
    # Check symmetry of the return prediction on the actual graph.
    for h in range(1, 20):
        rates = np.full(20, 0.065 * P)
        rates[h] = 0.065 * Q
        other = np.linalg.solve(np.diag(rates) + (P * Q / 600) * L, np.diag(rates))
        for lag in (1, 16, 32):
            assert (
                abs(np.linalg.matrix_power(other, lag)[h, h] - np.linalg.matrix_power(k, lag)[0, 0])
                < 1e-12
            )
    result = {}
    for lag in [1, 16, 32]:
        totals = []
        for tape in tapes:
            held = [present for _, present in tape]
            hits = sum(x and y for x, y in zip(held, held[lag:]))
            totals.append((hits, sum(held[:-lag])))
        result[str(lag)] = dict(
            prediction=float(np.linalg.matrix_power(k, lag)[0, 0]),
            home0=list(totals[0]),
            home13=list(totals[13]),
            pooled=[sum(x) for x in zip(*totals)],
        )
    return result


def comparison(path, F, k, lam, estimate, lag):
    # Non-overlapping intervals, with the boundary mark reused as next source.
    i = np.arange(0, len(path) - 2 * lag, 2 * lag)
    a = F[path[i], path[i + lag]]
    b = F[path[i], path[i + 2 * lag]]

    def moment(s):
        weights = np.linalg.matrix_power(k, s)
        mean = (1 + lam * P / 39) ** (-s)
        np.testing.assert_allclose((weights * F).sum(1), mean, atol=1e-12, rtol=0)
        var = (weights * F**2).sum(1) - mean**2
        np.testing.assert_allclose(var, var[0], atol=1e-12, rtol=0)
        return dict(
            lag=s,
            observed=float((a if s == lag else b).mean()),
            law=mean,
            empty_calibration=(1 + lam * estimate / 39) ** (-s),
            fixed_count_se=sqrt(var[0] / len(a)),
        )

    # For ANY fixed real frequency the log score is concave in cos(omega*lag).
    # Thus the worse of the two endpoints bounds it from below.
    score = min(
        sum(log(1 + (1 + y - 2 * c * x) / 4) for x, y in zip(a, b, strict=True)) for c in (-1, 1)
    )
    return dict(
        blocks=len(a),
        moments=[moment(lag), moment(2 * lag)],
        wave_log_score_lower=score,
    )


def modes(path, L, estimate):
    eye = np.eye(20, dtype=int)
    # Exact annihilating polynomial. The eigenvalues label contact scales only.
    poly = L @ (L @ L - 6 * L + 4 * eye) @ (L - 2 * eye) @ (L - 3 * eye) @ (L - 5 * eye)
    assert not np.any(poly)
    k = np.linalg.inv(eye + (P / 39) * L)
    w, basis = np.linalg.eigh(L)
    out = []
    for lam in SCALES:
        vectors = basis[:, abs(w - lam) < 1e-9]
        f = vectors @ vectors.T * 20 / vectors.shape[1]
        np.testing.assert_allclose(np.diag(f), 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(L @ f, lam * f, atol=1e-12, rtol=0)
        assert np.max(abs(f)) < 1 + 1e-12
        out.append(
            dict(
                scale=lam,
                rank=vectors.shape[1],
                tests=[comparison(path, f, k, lam, estimate, s) for s in LAGS],
            )
        )
    assert sum(record["rank"] for record in out) == 19

    # Positive control for the three-point recurrence, including a sine part.
    def wave(x):
        return np.cos(x) + 0.3 * np.sin(x)

    for lag in LAGS:
        t = lag * 0.31
        assert abs(1 + wave(2 * t) - 2 * np.cos(t) * wave(t)) < 1e-12
    return out


def loops(legs, mesh, D, C):
    """Oriented reserve crossings. A signed loop is a control for gradients."""
    assert not np.any(D @ C)
    counts = np.zeros(30, int)
    variances = np.zeros(12, int)
    for start, finish in legs:
        edge = mesh.pair.tolist().index(sorted([start, finish]))
        counts[edge] += int(D[start, edge])
        variances += (C[D[start] != 0] ** 2).sum(0)
    assert not np.any(D @ counts)
    return dict(
        signed=(counts @ C).tolist(),
        conditional_variances_times_three=variances.tolist(),
    )


def collect(records=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert d.OFFER_WEIGHTS == (0.65, 0.25, 0.1) and d.BETA == 1 / 16
    reports, delivery = pulse.delivered() if records is None else records
    tapes, path, legs, calibration = readings(reports)
    mesh, D, C = d.graph()
    assert {tuple(h) for paid, h, *_ in reports if not paid} == set(map(tuple, mesh.pair))
    L = D @ D.T
    assert np.all(np.diag(L) == 3)
    return dict(
        archive_sha256=pulse.ARCHIVE_HASH,
        journal_sha256=pulse.JOURNAL_HASH,
        delivery=delivery,
        empty_calibration=calibration,
        holder_marks=len(path),
        fixed_ready_load=fixed(tapes, L),
        holder_ready_load=modes(path, L, calibration["p"]),
        loop_controls=loops(legs, mesh, D, C),
    )


def verify(records=None):
    result = collect(records)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet signal comparison changed")
    return result


if __name__ == "__main__":
    comparison_result = verify()
    print(json.dumps(comparison_result["holder_ready_load"][3], indent=2))
