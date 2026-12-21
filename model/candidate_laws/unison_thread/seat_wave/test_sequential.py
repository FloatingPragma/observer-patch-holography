"""Verify the sealed survey and causal forecasts by independent batch conditioning."""

import json
from hashlib import sha256
from itertools import chain
from math import log, sqrt

import numpy as np
import pytest
from scipy.linalg import cholesky, eigh, solve_triangular
from scipy.special import gammaincc

from model.candidate_laws.unison_thread import window
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_wave import (
    sequential as f,
)
from model.candidate_laws.unison_thread.seat_wave import (
    settle as s,
)
from model.candidate_laws.unison_thread.seat_wave import (
    test_wave as audit,
)

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

NEW = tuple(str(k) for k in range(1942001, 1942007))
OLD = tuple(str(k) for k in range(1932001, 1932007))
ALPHA = 0.01 / 60


@pytest.fixture(scope="module")
def deliveries():
    # verified() replays the whole law, checks both seals and all active
    # records, and returns receiver 0's delivery without the simulation seed.
    fresh = json.loads(s.FILTER.read_bytes())
    assert (
        fresh["sequential"]
        == sha256((s.HERE / "FILTER_PLAN.md").read_bytes()).hexdigest()
    )
    assert tuple(fresh["cases"]) == NEW
    earlier = s.verified(s.FUTURE, s.RESERVED, s.reserve_pin())
    later = s.verified(s.FILTER, s.CHECKS, s.filter_pin())
    data = {k: (h, t) for k, h, t in chain(s.records(), earlier, later)}
    assert tuple(data) == audit.KEYS + OLD + NEW
    for k, n in zip(NEW, (122, 367, 54, 178, 67, 68), strict=True):
        h, t = data[k]
        row = fresh["cases"][k]
        assert "seed" not in h and h["passes"] == len(t["lo"]) == row["writes"] == n
        assert h["stop_flags"][:-1] == [3] * n and h["stop_flags"][-1] != 3
        left, right = row["seals"]
        assert left["active_sha256"] == right["active_sha256"]
        for rec, home, lag in ((left, 0, 23), (right, 319, 21)):
            assert rec["receiver"] == home and rec["first"] == 0
            assert rec["last_repair"] == n
            assert rec["seal"] - 1 == rec["last_receipt"] == n + lag
    return data


def instrument(h, t):
    # Build another orthonormal basis of the weighted five-dimensional
    # space. Read transfers from the higher endpoint's words.
    ends, c, w = audit.chart(h)
    b = np.sqrt(w)[:, None] * c
    val, u = eigh(b @ b.T)
    keep = abs(val - val[4]) < 1e-10
    assert keep.sum() == 5 and val[4] > val[3] + 1e-10
    basis = b.T @ u[:, keep] / sqrt(val[4])
    audit.close(basis.T @ basis, np.eye(5))
    j = audit.words(h, t, ends) @ basis
    y = (t["lo"] + t["hi"]) @ basis / 2
    kick = (c @ basis) * w[:, None] / 3
    force = -(t["rate"][..., 1::2] @ np.array([0.4, -0.6])) @ kick
    return y, j, force, (39 / 25) * kick.T @ kick, basis


def conditional(y, j, h, q):
    # Subtract deterministic cumulative drives for the four predictions.
    # The remaining covariance block (i,k) is min(i,k)Q + 3 δ_ik I.
    # In Q's basis, strictly lower Cholesky entries give predictions
    # from earlier whitened residuals. No gain or covariance recursion.
    t = len(y)
    drive = np.stack((j + h, j, h, np.zeros_like(j)), axis=1)
    mean = np.zeros_like(drive)
    mean[1:] = np.cumsum(drive[:-1], axis=0)
    values, axes = eigh(q)
    residual = (y[:, None, :] - mean) @ axes
    prediction = np.zeros_like(residual)
    power = 0.0
    for k, value in enumerate(values):
        cov = 3 * np.eye(t) + value * np.minimum.outer(np.arange(t), np.arange(t))
        lower = cholesky(cov, lower=True)
        z = solve_triangular(lower, residual[:, :, k], lower=True)
        prediction[:, :, k] = np.tril(lower, k=-1) @ z
        power += z[1:, 0] @ z[1:, 0]
    return (mean + prediction @ axes.T).transpose(1, 0, 2), power


def contrast(row, y, pred, clean):
    y = y[1:]
    n = y.size
    assert row["observations"] == n
    cases = dict(
        zip(("both", "no_loop", "no_transfer", "neither"), pred[:, 1:], strict=True)
    )
    cases["zero"] = np.zeros_like(y)
    assert set(row["rms"]) == set(cases)
    assert set(row["tests"]) == set(cases) - {"both"}
    ref = cases["both"]
    for name, v in cases.items():
        audit.close(row["rms"][name], np.linalg.norm(v - y) / sqrt(n))
        if name == "both":
            continue
        d = v - ref
        # Coefficient on each fresh electric error is -2d. Its variance
        # contribution is 3||2d||² even when d uses past errors.
        diff = np.vdot(d, v + ref - 2 * y)
        variance = 3 * np.vdot(2 * d, 2 * d)
        lower = diff - variance / 24 + 12 * log(ALPHA)
        test = row["tests"][name]
        audit.close(
            [test["advantage"], test["variance"], test["lower"]],
            [diff, variance, lower],
            1e-8,
        )
        assert test["improved"] == (lower > 0)
        # Archive audit only. Check actual coverage on these six starts.
        if clean is not None:
            assert np.vdot(d, v + ref - 2 * clean[1:]) >= lower


def audit_noise(k, h, t, basis, y):
    # After freezing the forecasts, remove the synthetic instrument errors
    # for a check of the statistical bound. No seed enters a reader.
    rng = np.random.default_rng(int(k))
    assert np.array_equal(
        np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=320)], h["initial_loads"]
    )
    assert np.array_equal(rng.permutation(320), h["ballots"])
    raw = rng.standard_normal((len(y), 2088))
    opening = sqrt(1.5) * (raw[:, :480] + raw[:, 480:960])
    clean = y - opening @ basis
    audit.close(clean[0], 0)
    audit.close(clean[1:], (t["close"][:-1] - sqrt(3) * raw[:-1, -480:]) @ basis)
    return clean


def test_batch_forecasts(deliveries):
    saved = json.loads((s.HERE / "filter.json").read_bytes())
    for k, (head, tape) in deliveries.items():
        row = saved[k]
        y, j, h, q, basis = instrument(head, tape)
        expected, chi = conditional(y, j, h, q)
        pred, power = f.sequence(y, j, h, q)
        audit.close(pred, expected)
        audit.close(power, chi)
        control = row["innovation"]
        n = y[1:].size
        tail = gammaincc(n / 2, chi / 2)
        assert control["df"] == n
        audit.close([control["chi2"], control["tail"]], [chi, tail])
        assert control["reject"] == (tail < ALPHA)
        clean = audit_noise(k, head, tape, basis, y) if k in NEW else None
        for name, scale in (("unshrunk", 1), ("half", 0.5)):
            contrast(row[name], y, expected * scale, clean)


def test_no_future_readings(deliveries):
    for k in NEW:
        head, tape = deliveries[k]
        data = f.inputs(head, tape)
        pred, _ = f.sequence(*data)
        for cut in (1, 2, head["passes"] // 2, head["passes"] - 1):
            # Real earlier records only. Add a blank target to ask for
            # the next forecast. Alter all withheld columns separately below.
            h, t = window.through(head, tape, cut)
            t["rate"] = tape["rate"][:cut]
            y, j, force, q = f.inputs(h, t)

            def append(a):
                return np.vstack((a, np.zeros_like(a[:1])))

            small, _ = f.sequence(append(y), append(j), append(force), q)
            audit.close(pred[:, : cut + 1], small)
            for field in range(3):
                alt = [x.copy() for x in data]
                alt[field][cut:] += 1.0
                other, _ = f.sequence(*alt)
                np.testing.assert_array_equal(other[:, : cut + 1], pred[:, : cut + 1])
                if cut + 1 < head["passes"]:
                    assert not np.allclose(other[0, cut + 1], pred[0, cut + 1])


def test_independent_stable_frequency_exclusion(deliveries):
    saved = json.loads((s.HERE / "filter.json").read_bytes())
    for k in NEW:
        item = saved[k]["free_wave"]
        assert item["reject"] == (k == "1942002")
        y, j, *_ = instrument(*deliveries[k])
        audit.close(gammaincc(y.size / 2, item["threshold"] / 2), ALPHA, 1e-12)
        assert item["df"] == y.size
        if item["reject"]:
            floor, count = audit.independent_cover(y, j, item["chi2"])
            print(k, floor, count)
            assert np.isfinite(floor) and floor > item["chi2"] > item["threshold"]
        else:
            assert item["surviving"]


def test_whole_report(deliveries, monkeypatch):
    # Reuse the exact validated deliveries, including all prior controls.
    def first():
        for k in audit.KEYS:
            yield k, *deliveries[k]

    def rest(path, book, pin):
        if path == s.FUTURE:
            assert (book, pin) == (s.RESERVED, s.reserve_pin())
            keys = OLD
        else:
            assert (path, book, pin) == (s.FILTER, s.CHECKS, s.filter_pin())
            keys = NEW
        for k in keys:
            yield k, *deliveries[k]

    monkeypatch.setattr(s, "records", first)
    monkeypatch.setattr(s, "verified", rest)
    check_readings(f.report(), json.loads((s.HERE / "filter.json").read_bytes()))


def test_portable_readings(deliveries):
    path = s.HERE / "readings.npz"
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "9546321b563b2d516ebddde51e65854ce39bf49f664c3fc68e64934a835bd313"
    )
    with np.load(path, allow_pickle=False) as archive:
        p = archive["projection"]
        audit.close(p.T @ p, np.eye(5))
        for key, (head, tape) in deliveries.items():
            ends, c, w = audit.chart(head)
            np.testing.assert_array_equal(ends.T, archive["edges"])
            np.testing.assert_array_equal(c, archive["incidence"])
            drive = audit.words(head, tape, ends)
            kick = (w[:, None] * c) @ p / 3
            y = (tape["hi"] + tape["lo"]) @ p / 2
            fields = -(tape["rate"][:, :, 1::2] @ np.array([0.4, -0.6])) @ kick
            for name, expected in zip(
                ("opening", "transfer", "loop", "covariance"),
                (y, drive @ p, fields, 1.56 * kick.T @ kick),
                strict=True,
            ):
                audit.close(archive[key + "_" + name], expected)
