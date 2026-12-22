"""Audit Thread wave claims from authenticated deliveries in a second basis."""

import json
from hashlib import sha256
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import eigh, solveh_banded
from scipy.special import gammaincc

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_loom.connection import Mesh
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.local_signal.feedback import full_digest
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_wave import read
from model.candidate_laws.unison_thread.seat_wave import settle as s

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

KEYS = ("1892001", "1892002", "1892003", "1922001", "1922002", "1922003")
WRITES = (173, 60, 34, 99, 95, 41)


def close(x, y, tol=1e-9):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


@pytest.fixture(scope="module")
def deliveries():
    old = json.loads((s.HERE.parent / "seat_stress/view/manifest.json").read_bytes())
    fresh = json.loads((s.HERE / "receipts.json").read_bytes())
    assert fresh["wave"] == sha256((s.HERE / "PLAN.md").read_bytes()).hexdigest()
    assert tuple(old["cases"]) == KEYS[:3]
    assert tuple(fresh["cases"]) == KEYS[3:]
    cases = {**old["cases"], **fresh["cases"]}
    output = {}
    for key, t in zip(KEYS, WRITES, strict=True):
        case = cases[key]
        sample = law.simulate(2, int(key), late=True)
        assert full_digest(sample) == case["full"]
        h, q, hands, seal = law.deliver(*sample, 0)
        other, v, second, partner = law.deliver(*sample, 319)
        assert h == other and "seed" not in h
        assert [seal, partner] == case["seals"]
        assert seal["active_sha256"] == partner["active_sha256"]
        assert h["passes"] == t == case["writes"]
        assert h["strict_repairs"] == case["strict"]
        last = int(0 in h["final_loads"]) + 2 * int(2 in h["final_loads"])
        assert last < 3 and h["stop_flags"] == [3] * t + [last]
        assert np.array_equal(hands, second)
        for rec, node, lag in ((seal, 0, 23), (partner, 319, 21)):
            assert rec["receiver"] == node and rec["first"] == 0
            assert rec["last_repair"] == t
            assert rec["last_receipt"] == t + lag == rec["seal"] - 1
        assert q.keys() == v.keys()
        for k in q:
            np.testing.assert_array_equal(q[k], v[k], strict=True)
        output[key] = h, q
    return output


def chart(h):
    mesh = Mesh(h)
    incidence = np.zeros((162, 480))
    for row, slots, reverse in mesh.rings:
        for i, j, back in zip(row, slots, reverse, strict=True):
            incidence[i, j] = 1 - 2 * back.astype(int)
    assert np.all(np.abs(incidence).sum(0) == 2)
    weight = 6 / np.bincount(np.ravel(h["faces"]))
    return mesh.ends.T, incidence, weight


def words(h, q, ends):
    # Read gains on the higher endpoint and reverse the transfer.
    lo, hi = ends
    t = h["passes"]
    c = sphere._codes(h).reshape(320, t, 3).transpose(1, 0, 2)
    match = q["lab"][:, hi] == lo[None, :, None]
    assert np.all(match.sum(-1) == 1)
    code = (c[:, hi] * match).sum(-1).astype(int)
    return code // 27 - code // 3 % 3


def test_independent_meter_balance(deliveries):
    for key, (h, q) in deliveries.items():
        ends, c, w = chart(h)
        j = words(h, q, ends)
        t = h["passes"]
        x = (q["lo"] + q["hi"]) / 2
        y = q["rate"][..., 1::2] @ np.array([0.4, -0.6])
        residual = np.diff(x, axis=0) - j[:-1] + y[:-1] @ (w[:, None] * c) / 3
        # After evaluating the readings, replay the RNG only for audit.
        # The sum and difference of the two Gaussian draws are orthogonal.
        rng = np.random.default_rng(int(key))
        loads = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=320)]
        assert np.array_equal(loads, h["initial_loads"])
        assert np.array_equal(rng.permutation(320), h["ballots"])
        raw = rng.standard_normal((t, 2088))
        offers = sqrt(6) * raw[:, :960].reshape(t, 2, 480)
        close(q["lo"] - q["hi"], offers[:, 0] - offers[:, 1])
        opening = offers.mean(1)
        close(x[0], opening[0])
        close(x[1:] - opening[1:], q["close"][:-1] - sqrt(3) * raw[:-1, -480:])
        loop = sqrt(3) * raw[: t - 1, 960:1608].reshape(t - 1, 162, 4)
        dy = (2 * loop[..., 1] - 3 * loop[..., 3]) / 5
        close(residual, np.diff(opening, axis=0) + (dy * w) @ c / 3)


def profile(x, j, a, g=None):
    # Second differences have full row rank even at a=0 and a=4.
    # Their error covariance is 3 times a pentadiagonal Gram matrix.
    r = np.diff(x, n=2, axis=0) + a * x[1:-1]
    force = np.diff(j[:-1], axis=0)
    k = a - 2
    matrix = np.broadcast_to(np.array([2 + k * k, 2 * k, 1])[:, None], (3, len(r)))
    z = solveh_banded(3 * matrix, np.column_stack((r, force)), lower=True)
    u, v = np.hsplit(z, 2)
    if g is None:
        g = np.sum(force * u) / np.sum(force * v)
    return np.sum((r - g * force) * (u - g * v)), g


def balance(x, j, rate, kick):
    y = rate[:-1, :, 1::2] @ np.array([0.4, -0.6])
    residual = np.diff(x, axis=0) - j[:-1] + y @ kick
    # Stack in time order. With the same angular projection on successive
    # writes the sole nonzero lag in the covariance is minus 3 I.
    t, rank = residual.shape
    gram = 6 * np.eye(rank) + (39 / 25) * kick.T @ kick
    lower = np.zeros((rank + 1, t * rank))
    for d in range(rank):
        block = lower[d].reshape(t, rank)
        block[:, : rank - d] = np.diag(gram, -d)
    lower[-1] = -3
    r = residual.ravel()
    return r @ solveh_banded(lower, r, lower=True)


def check_score(row, value, df):
    close(row["chi2"], value, 2e-8)
    assert row["df"] == df
    tail = gammaincc(df / 2, value / 2)
    close(row["tail"], tail, 1e-8)
    assert row["reject"] == (tail < 0.01 / 144)


def cases(deliveries):
    table = json.loads((s.HERE / "results.json").read_bytes())
    assert tuple(table) == KEYS
    for key, (h, q) in deliveries.items():
        t = h["passes"]
        assert t == table[key]["writes"]
        ends, c, w = chart(h)
        transfer = words(h, q, ends)
        rows = table[key]["bands"]
        assert len(rows) == 4
        for row, (method, rank) in zip(
            rows,
            [("paper", 3), ("paper", 5), ("weighted", 3), ("weighted", 5)],
            strict=True,
        ):
            assert row["kind"] == method and row["rank"] == rank
            b = c if method == "paper" else np.sqrt(w)[:, None] * c
            values, base = eigh(b @ b.T)
            assert abs(values[0]) < 1e-10 < values[1]
            lam = values[1 if rank == 3 else 4]
            select = np.abs(values - lam) < 1e-10
            assert select.sum() == rank
            close(row["eigenvalue"], lam)
            p = b.T @ base[:, select] / sqrt(lam)
            close(p.T @ p, np.eye(rank))
            x = 0.5 * (q["lo"] + q["hi"]) @ p
            j = transfer @ p
            kick = (w[:, None] * c) @ p / 3
            yield key, row, x, j, q["rate"], kick


def test_fixed_and_balance_statistics(deliveries):
    for _, row, x, j, rate, kick in cases(deliveries):
        a = row["eigenvalue"] / 9
        t, rank = x.shape
        for name, value, g in [
            ("fixed", a, 1),
            ("free_gain", a, None),
            ("no_input", a, 0),
            ("no_force", 0, 1),
        ]:
            score, gain = profile(x, j, value, g)
            check_score(row[name], score, (t - 2) * rank - (g is None))
            close(row[name]["gain"], gain, 1e-8)
        check_score(row["balance"], balance(x, j, rate, kick), (t - 1) * rank)


def test_cover_against_feasible_profiles(deliveries):
    for _, row, x, j, _, _ in cases(deliveries):
        wave = row["free_wave"]
        lower = wave["chi2"]
        check_score(wave, lower, x.size)
        threshold = wave["threshold"]
        close(gammaincc(x.size / 2, threshold / 2), 0.01 / 144, 1e-13)
        assert wave["reject"] == (not wave["surviving"])
        # Compare to fixed-frequency fits across the stable range,
        # including the edges and very small surviving frequencies.
        points = np.r_[
            np.linspace(0, 4, 65), np.linspace(0, 0.0078125, 33), row["eigenvalue"] / 9
        ]
        for a in points:
            feasible, _ = profile(x, j, a)
            assert lower <= feasible + 1e-6
            if feasible <= threshold:
                assert any(low <= a <= high for low, high in wave["surviving"])


def independent_cover(x, j, goal):
    """Use time-domain discrepancy and Young's inequality over [0,4].

    D(a) = D(c) + delta P with PP' = I selects the interior. For
    |delta| <= radius and any eta > 0 a covariance upper envelope is
    3 ((1+eta) D(c)D(c)' + (1+1/eta) radius^2 I). Its inverse gives a
    lower bound. Remove the common gain, then minimize over delta.
    No endpoint freedoms, frequency transforms or spectral bins enter.
    """
    eta = 0.0004
    interior = x[1:-1]
    base = np.diff(x, n=2, axis=0)
    force = np.diff(j[:-1], axis=0)

    def bound(c, radius):
        k = c - 2
        diag = np.array([2 + k * k + radius**2 / eta, 2 * k, 1])
        cov = np.broadcast_to(3 * (1 + eta) * diag[:, None], (3, len(base)))
        center = base + c * interior
        z = solveh_banded(
            cov,
            np.column_stack((center, interior, force)),
            lower=True,
            check_finite=False,
        )
        lifted, slope, f = np.hsplit(z, 3)
        denom = (force * f).sum()
        lifted -= f * ((force * lifted).sum() / denom)
        slope -= f * ((force * slope).sum() / denom)
        delta = max(
            -radius, min(radius, -(center * slope).sum() / (interior * slope).sum())
        )
        return ((center + delta * interior) * (lifted + delta * slope)).sum()

    todo = [(2.0, 2.0)]
    lowest = np.inf
    bins = 0
    while todo:
        c, r = todo.pop()
        value = bound(c, r)
        if value > goal:
            lowest = min(value, lowest)
            bins += 1
        else:
            assert r > 2.0 ** (-25), (c, r, value)
            todo.extend([(c - r / 2, r / 2), (c + r / 2, r / 2)])
    return lowest, bins


def test_independent_exclusion(deliveries):
    count = 0
    for key, row, x, j, _, _ in cases(deliveries):
        if key != "1892001" or row["rank"] != 5:
            continue
        wave = row["free_wave"]
        assert wave["initial_min"] < wave["threshold"] < wave["chi2"]
        score, bins = independent_cover(x, j, wave["chi2"])
        print(row["kind"], score, bins)
        assert np.isfinite(score) and score > wave["chi2"] > wave["threshold"]
        count += 1
    assert count == 2


def test_report_from_verified_deliveries(deliveries, monkeypatch):
    # Reuse only the verified receiver-0 packets from this test's replays.
    def source():
        for key, (h, q) in deliveries.items():
            yield key, h, q

    monkeypatch.setattr(s, "records", source)
    check_readings(read.report(), json.loads((s.HERE / "results.json").read_bytes()))
