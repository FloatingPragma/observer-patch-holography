"""Review the sealed receiver forecasts and independently bound the stable family."""

import json
from hashlib import sha256
from itertools import chain
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import cholesky_banded, eigh, solve_banded, solveh_banded
from scipy.special import gammaincc, ndtr

from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_wave import forecast as f
from model.candidate_laws.unison_thread.seat_wave import settle as s
from model.candidate_laws.unison_thread.seat_wave import test_wave as audit

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

KEYS = tuple(str(i) for i in range(1932001, 1932007))
ALPHA = 0.01 / 30


@pytest.fixture(scope="module")
def histories():
    # Full service regenerations against the pinned Collider receipts.
    saved = json.loads((s.HERE / "validation.json").read_bytes())
    assert tuple(saved["cases"]) == KEYS
    assert (
        saved["forecast"]
        == sha256((s.HERE / "FORECAST_PLAN.md").read_bytes()).hexdigest()
    )
    for key, writes in zip(KEYS, (242, 79, 9, 422, 12, 66), strict=True):
        row = saved["cases"][key]
        assert row["writes"] == writes
        left, right = row["seals"]
        assert left["active_sha256"] == right["active_sha256"]
        for seal, home, delay in ((left, 0, 23), (right, 319, 21)):
            assert seal["receiver"] == home and seal["first"] == 0
            assert seal["last_repair"] == writes
            assert seal["last_receipt"] == seal["seal"] - 1 == writes + delay
    data = {}
    fresh = s.verified(s.FUTURE, s.RESERVED, s.reserve_pin())
    for key, h, q in chain(s.records(), fresh):
        assert "seed" not in h and h["passes"] == len(q["rate"])
        data[key] = (h, q)
    assert tuple(data) == audit.KEYS + KEYS
    return data


def examples(histories):
    saved = json.loads((s.HERE / "forecast.json").read_bytes())
    assert tuple(saved) == audit.KEYS + KEYS
    for key, (head, q) in histories.items():
        ends, c, w = audit.chart(head)
        b = np.sqrt(w)[:, None] * c
        values, base = eigh(b @ b.T)
        lam = values[4]
        same = abs(values - lam) < 1e-10
        assert same.sum() == 5 and values[3] < lam - 1e-10
        p = b.T @ base[:, same] / sqrt(lam)
        j = audit.words(head, q, ends) @ p
        x = (q["lo"] + q["hi"]) @ p / 2
        angle = q["rate"][..., 1::2] @ np.array([0.4, -0.6])
        kick = w[:, None] * (c @ p) / 3
        h = -angle @ kick
        # The source extraction can run with every electric reading
        # hidden and every later loop measurement omitted.
        end = len(j) // 2
        partial, cov = f.measured({"rate": q["rate"][:end]}, c, p)
        audit.close(partial, h[:end])
        audit.close(cov, (39 / 25) * kick.T @ kick)
        yield key, saved[key], x, j, h, lam / 9, kick


def test_time_domain_exclusion(histories):
    for key, row, x, j, _, a, _ in examples(histories):
        wave = row["free_wave"]
        assert wave["df"] == x.size and x.shape[1] == 5
        audit.close(gammaincc(x.size / 2, wave["threshold"] / 2), ALPHA, 1e-12)
        assert wave["reject"] == (key in ("1892001", "1932001", "1932004"))
        for probe in (0.0, 0.0001, a, 1.0, 2.0, 3.0, 4.0):
            feasible, _ = audit.profile(x, j, probe)
            assert wave["chi2"] < feasible + 1e-6
            if feasible <= wave["threshold"]:
                assert any(left <= probe <= right for left, right in wave["surviving"])
        if key in ("1932001", "1932004"):
            floor, count = audit.independent_cover(x, j, wave["chi2"])
            print(key, floor, count)
            assert np.isfinite(floor) and floor > wave["chi2"] > wave["threshold"]


def whitened(residual, kick):
    """First differences of cumulative errors give block tridiagonal noise.

    Leave the first reading in place. It has opening noise only. Every
    other row also uses the preceding opening and one loop reading.
    """
    t, w = residual.shape
    delta = np.diff(residual, axis=0, prepend=np.zeros((1, w))).ravel()
    diag = 6 * np.eye(w) + (39 / 25) * kick.T @ kick
    gram = np.zeros((w + 1, t * w))
    for i in range(w):
        block = gram[i].reshape(t, w)
        block[1:, : w - i] = np.diag(diag, -i)
    gram[0, :w] = 3
    gram[w, :-w] = -3
    factor = cholesky_banded(gram, lower=True)
    z = solve_banded((w, 0), factor, delta)
    return z @ z


def remaining(v, j, a):
    # Orthogonal complement in time using only D and its pentadiagonal
    # Gram, independently of the oscillator's particular solution.
    gain = audit.profile(v, j, a)[1]
    r = np.diff(v, n=2, axis=0) + a * v[1:-1] - gain * np.diff(j[:-1], axis=0)
    diag = np.array([2 + (a - 2) ** 2, 2 * (a - 2), 1])
    z = solveh_banded(np.broadcast_to(diag[:, None], (3, len(r))), r, lower=True)
    out = np.zeros_like(v)
    out[:-2] += z
    out[1:-1] += (a - 2) * z
    out[2:] += z
    return out


def contrast(item, obs, direction):
    norm = np.linalg.norm(direction)
    if norm < 1e-10:
        assert item is None
        return
    z = (obs * direction).sum() / (sqrt(3) * norm)
    audit.close([item["norm"], item["z"], item["tail"]], [norm, z, ndtr(-z)], 2e-7)
    assert item["aligned"] == (ndtr(-z) < ALPHA)


def independent_forecast(j, h, a):
    # Causal convolutions. Forecast i uses kicks and transfers at
    # labels strictly below i, even for the step with initial kick h[0].
    t = len(j)
    prior = np.tri(t, k=-1)
    step = np.zeros_like(j)
    step[1] = j[0] + h[0]
    for i in range(2, t):
        step[i] = (2 - a) * step[i - 1] - step[i - 2] + j[i - 1] - j[i - 2]
    return dict(
        measured=prior @ (j + h), transfer=prior @ j, step=step, zero=np.zeros_like(j)
    )


def test_forecasts_and_contrasts(histories):
    for _, row, x, j, h, a, kick in examples(histories):
        t, w = x.shape
        assert row["writes"] == t and row["intervals"] == t - 1
        pred = independent_forecast(j, h, a)
        assert pred.keys() == row["rms"].keys()
        for name, v in pred.items():
            audit.close(
                np.linalg.norm(x[1:] - v[1:]) / sqrt((t - 1) * w), row["rms"][name]
            )
        y = pred["measured"]
        item = row["calibrated"]
        stat = whitened(x - y, kick)
        assert item["df"] == x.size
        tail = gammaincc(x.size / 2, stat / 2)
        audit.close([stat, tail], [item["chi2"], item["tail"]])
        assert item["reject"] == (tail < ALPHA)
        contrast(row["surface"], x, remaining(y, j, a))
        contrast(row["linear"], x, remaining(y, j, 0))
        contrast(row["transfer"], x - pred["transfer"], y - pred["transfer"])


def test_prefix_access(histories):
    for key, _, _, j, h, a, _ in examples(histories):
        if key not in KEYS:
            continue
        pred = f.forecasts(j, h, a)
        reference = independent_forecast(j, h, a)
        for name, v in reference.items():
            audit.close(pred[name], v)
        for cut in (0, 1, 2, len(j) // 2, len(j) - 2, len(j) - 1):
            future = j.copy(), h.copy()
            future[0][cut:] += 7.25
            future[1][cut:] -= 2.0
            other = f.forecasts(*future, a)
            for name in pred:
                np.testing.assert_array_equal(
                    pred[name][: cut + 1], other[name][: cut + 1]
                )
            if cut + 1 < len(j):
                audit.close(
                    other["measured"][cut + 1] - pred["measured"][cut + 1], 5.25
                )


def test_regenerated_report(histories, monkeypatch):
    # The fixture used the actual full runs. Avoid settling them twice.
    def initial():
        for k in audit.KEYS:
            yield k, *histories[k]

    def later(path, book, pin):
        assert (path, book, pin) == (s.FUTURE, s.RESERVED, s.reserve_pin())
        for k in KEYS:
            yield k, *histories[k]

    monkeypatch.setattr(s, "records", initial)
    monkeypatch.setattr(s, "verified", later)
    check_readings(f.report(), json.loads((s.HERE / "forecast.json").read_bytes()))
