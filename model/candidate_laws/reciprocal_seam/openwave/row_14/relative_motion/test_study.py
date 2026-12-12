"""Independent seam histories, clock spacings and the direction control."""

from itertools import combinations_with_replacement, product
from fractions import Fraction
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_14.relative_motion import (
    study as s,
)

R = json.loads((s.HERE / "result.json").read_text())


def test_replay():
    assert R == s.run()


def test_field_records():
    t, c, area, div, *_ = s.src.prior.loc.src.chart(1)
    C = c.toarray()
    lap = (C / area) @ C.T
    k, X = np.linalg.eigh(lap)
    X = X[:, -26:]
    k = k[-26:]
    j = t.seams.index((52, 56))
    nu = np.sqrt(k - k**2 / 36)
    norm = X * np.sqrt(9 * k / nu)
    norm *= np.sign(norm[j])
    extra = (norm[:, -2] + 1j * norm[:, -1]) / np.sqrt(2)
    momentum = (
        C.T
        @ (
            norm[:, -2] * (1 / 6 - 1j * nu[-2] / k[-2])
            + 1j * norm[:, -1] * (1 / 6 - 1j * nu[-1] / k[-1])
        )
        / np.sqrt(2)
    )
    # Reversing the initial phase choice conjugates the mode weights only.
    reverse = (norm[:, -2] - 1j * norm[:, -1]) / np.sqrt(2)
    flipped = (
        C.T
        @ (
            norm[:, -2] * (1 / 6 - 1j * nu[-2] / k[-2])
            - 1j * norm[:, -1] * (1 / 6 - 1j * nu[-1] / k[-1])
        )
        / np.sqrt(2)
    )
    states = []
    for a, b, x, y, cols in [
        (50, 56, 53, 40, [49, 51, 48, 52, 54, 55]),
        (72, 50, 54, 51, [74, 75, 53, 73, 52, 55]),
    ]:
        q = np.zeros(80)
        q[[a, b]] = -3
        q[cols] = 1
        static = np.linalg.lstsq(div.toarray(), q, rcond=None)[0]
        for i, moved in product((0, 1), repeat=2):
            e = static.copy()
            for u, v, d in [(a, x, i), (b, y, moved)]:
                e[t.seams.index(tuple(sorted((u, v))))] += 3 * d * (1 if u < v else -1)
            states.append(e)
    E = np.stack([*states, extra, reverse], axis=1)
    flux = np.column_stack([np.zeros((C.shape[1], 8)), momentum, flipped])
    events = {r["age"]: r for r in R["windows"]}
    for n in range(max(events) + 1):
        if n in events:
            data = events[n]
            x = (X.T @ E[:, :8]).real / np.sqrt(k[:, None])
            p = (X.T @ C @ (flux[:, :8] / area[:, None])).real / np.sqrt(k[:, None])
            b = (nu[:, None] * x + 1j * (p - k[:, None] * x / 6)) / np.sqrt(
                36 * nu[:, None]
            )
            b *= np.sign(X[j])[:, None]
            signs = 2 * (b[24].conj() * b[25]).imag
            raw = R["native"]["currents"][R["native"]["ages"].index(n)]
            assert max(abs(signs.reshape(2, 2, 2).mean(axis=1).ravel() - raw)) < 1e-9
            power = 2 * abs(E[j, -2:]) ** 2
            for count in (1, 2):
                assert (
                    np.max(abs(np.array(data["excess"][count - 1]) - count * power))
                    < 1e-8
                )
            for i, g in enumerate(E[j, :8].reshape(2, 4)):
                base = norm[j] @ norm[j] + np.mean(abs(g) ** 2)
                assert (
                    np.max(abs(np.array(data["raw"][i]) - base - np.r_[0, power]))
                    < 1e-8
                )
        flux -= C.T @ E / 3
        E += C @ (flux / area[:, None]) / 3


def test_occupations_and_clock():
    t, c, area, D, *_ = s.src.prior.loc.src.chart(1)
    c = c.toarray()
    k = np.linalg.eigvalsh((c / area) @ c.T)[-26:]
    phase = np.arccos(1 - k / 18)
    assert abs(min(np.diff(phase)) - R["rotation_gap"]) < 1e-9
    labels = []
    for n in range(4):
        for ix in combinations_with_replacement(range(26), n):
            for branch in R["preparations"]:
                labels.append(
                    float(Fraction(branch["steady"])) / 6 + sum(phase[i] for i in ix)
                )
        y = np.sort(labels)
        low = R["gaps"][n]["lower_units"] / R["unit"]
        assert 0 < low <= min(np.diff(y)) < low + 4e-13
        assert y[-1] - y[0] < np.pi
    for cap in R["limits"]:
        assert cap["mean"] > max(w["occupation"] for w in R["preparations"])
        assert cap["limit"] > 2 * np.pi / (low * R["window"]) + 2 * np.sqrt(
            cap["mean"] ** 4 / 24
        )
    assert R["limits"][0]["limit"] < 0.002671


def test_direction_reversal():
    # Use only the raw single-contact comparisons for the reconstructed sign.
    h = R["rotation_gap"] * 455
    for column in range(2):
        raw = {a["age"]: a["raw"][column] for a in R["windows"]}
        p = {n: (v[1] - v[2]) / R["contrast"] for n, v in raw.items()}
        for n, sign in [(0, 1), (909, -1)]:
            x = (p[n + 455] - p[n] * np.cos(h)) / np.sin(h)
            assert 0.99999 < sign * x < 1.00001
    assert R["work"][0] > 5 and abs(2 * R["work"][0] - R["work"][1]) < 1e-9


def test_launch_half_step():
    delta = R["rotation_gap"]
    base = np.array(R["native"]["currents"][3])
    for t, row in zip(R["native"]["ages"], R["native"]["currents"], strict=True):
        expected = base * np.sin((t + 0.5) * delta) / np.sin(455.5 * delta)
        assert max(abs(row - expected)) < 1e-9
