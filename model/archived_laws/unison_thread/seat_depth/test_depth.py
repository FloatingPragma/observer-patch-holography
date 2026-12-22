"""Audit the releases and extract the moments without using the drive generator."""

import json
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import eigh

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_loom.connection import Mesh
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_depth import local, read
from model.candidate_laws.unison_thread.seat_depth import settle as s

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def test_complete_replays_and_release():
    assert len(s.BOOK) == 36
    full = set()
    for setting, data, row in s.load():
        level, arm, power, side = setting
        sample = s.replay_opening(setting, data["lo"], data["hi"])
        rebuilt, receipt = s.extract(sample, setting)
        assert receipt == {k: row[k] for k in receipt}
        assert data.keys() == rebuilt.keys()
        for name in data:
            np.testing.assert_array_equal(data[name], rebuilt[name], strict=True)
        full.add(row["full"])
        info, tape, _, seal = law.deliver(*sample, 0)
        assert "seed" not in info and seal == row["seals"][0]
        assert info["passes"] == 9 and info["stop_flags"] == [3] * 9 + [0]
        assert seal["seal"] == {1: 21, 2: 33}[level]
        n = len(info["faces"])
        initial = np.ones(n, int)
        initial[0], initial[1] = 2, 0
        assert np.array_equal(info["initial_loads"], initial)
        w = sphere._codes(info).reshape(n, 9, 3)
        assert np.all(w[:, :8] // 27 == initial[:, None, None])
        assert np.all(w[:, :8] // 3 % 3 == initial[:, None, None])
        assert np.all(w[:, 8, 2] // 3 % 3 == 1)
        a, b = Mesh(info).ends.T
        m = len(a)
        # Post-check the complete ordinary random supply. There is no
        # conditioning on gains, sign answers or survival to a label.
        rng = np.random.default_rng(1900001 + 1000 * level)
        rng.integers(7, size=n)
        assert np.array_equal(rng.permutation(n), info["ballots"])
        errors = rng.standard_normal((9, 3 * m + 4 * (n // 2 + 2)))
        raw = errors[:, : 2 * m].reshape(9, 2, m)
        z = (tape["lo"] - tape["hi"]) / sqrt(12)
        polarity = np.sign(raw[:, 0] - raw[:, 1])
        hold = (a == 0) | (b == 0) | (a == 1) | (b == 1)
        assert hold.sum() == 6
        for k in np.flatnonzero(hold):
            polarity[:8, k] = 1 if a[k] == 0 or b[k] == 1 else -1
        assert np.array_equal(np.sign(z), polarity)
        close(tape["lo"][0] + tape["hi"][0], sqrt(6) * raw[0].sum(0))
        close(np.abs(z[1:8]), np.abs(raw[1:8, 0] - raw[1:8, 1]) / sqrt(2))
        # The first unheld comparisons include the six previously
        # controlled addresses. Verify their signs and magnitudes too.
        close(z[8], (raw[8, 0] - raw[8, 1]) / sqrt(2))
        # Independent opening centers cancel against the previous closes
        # once the corresponding meter errors are removed.
        zero = (tape["lo"] + tape["hi"]) / 2 - sqrt(6) * raw.mean(axis=1)
        close(zero[0], 0)
        close(zero[1:], tape["close"][:-1] - sqrt(3) * errors[:-1, -m:])
    assert len(full) == 36


def test_replay_rejects_a_different_opening():
    setting, data, _ = next(s.load())
    lo, hi = data["lo"], data["hi"]
    # Keep the contrast but change the mean. Then change just the drive.
    with pytest.raises(ValueError, match="prescribed drive"):
        s.replay_opening(setting, lo + 1e-8, hi + 1e-8)
    with pytest.raises(ValueError, match="prescribed drive"):
        s.replay_opening((*setting[:-1], -setting[-1]), lo, hi)
    # Some neighbours of these offers have no preimage under multiplication.
    shifted = np.nextafter(lo, np.inf)
    assert np.any(sqrt(6) * (shifted / sqrt(6)) != shifted)
    with pytest.raises(ValueError, match="offer scale"):
        s.replay_opening(setting, shifted, hi)


def independent_chart(head):
    mesh = Mesh(head)
    c = np.zeros((mesh.size, len(mesh.ends)))
    for sites, edges, reverse in mesh.rings:
        for corner, ids, sign in zip(sites, edges, reverse, strict=True):
            c[corner, ids] = 1 - 2 * sign.astype(int)
    root = np.sqrt(6 / np.bincount(np.ravel(head["faces"])))
    b = root[:, None] * c
    lam, base = eigh(b @ b.T)
    assert abs(lam[0]) < 1e-10 < lam[1]
    return b, root, lam, base


def prescribed_drive(b, lam, base, arm):
    """Reconstruct the specified coordinate projection using the SciPy bands."""
    template = np.zeros(len(b))
    for k in {"low": [1], "high": [-1], "mixed": [1, -1]}[arm]:
        band = base[:, abs(lam - lam[k]) < 1e-10]
        projector = band @ band.T
        lengths = np.sqrt(projector.diagonal())
        anchor = np.flatnonzero(lengths >= lengths.max() - 1e-10)[0]
        template += projector[:, anchor] / (lengths[anchor] * lam[k])
    pulse = template @ b
    return pulse / np.max(abs(pulse))


def test_moments_from_received_readings():
    # Use the registered first-contrast difference itself to infer the
    # detector. Recover all spectral weights, including off-target bands.
    published = json.loads((s.HERE / "results.json").read_bytes())
    check_readings(read.report(), published)
    deliveries = {setting: packet for setting, packet, _ in s.load()}
    for level in (1, 2):
        h = json.loads(deliveries[level, "low", 5, 1]["header"].item())
        b, root, lam, base = independent_chart(h)
        for arm in ("low", "high", "mixed"):
            stats = published[str(level)]["arms"][arm]
            assert stats["passed"]
            prescribed = prescribed_drive(b, lam, base, arm)
            values = []
            for j, power in enumerate((5, 11, 17)):
                x, y = (deliveries[level, arm, power, sign] for sign in (-1, 1))
                phases = np.stack([(a["lo"] - a["hi"]) / sqrt(12) for a in (x, y)])
                drive = 2 ** (power - 1) * (phases[1] - phases[0])
                close(np.max(abs(drive)), 1)
                close(drive, prescribed)
                close(2**power * phases.mean(0), 2 * np.sign(phases[0]))
                # Build L's action directly in corner coordinates.
                template = b @ drive
                scale = np.linalg.norm(template)
                probe = template / scale
                weights = (base.T @ probe) ** 2
                low = weights[np.abs(lam - lam[1]) < 1e-10].sum()
                high = weights[np.abs(lam - lam[-1]) < 1e-10].sum()
                close(
                    [low, high],
                    {"low": (1, 0), "high": (0, 1), "mixed": (0.5, 0.5)}[arm],
                )
                # Sum signed traces after projection. Neither future
                # readings nor the final count can select the detector.
                readings = (y["rates"] - x["rates"])[:, :, [1, 3]]
                obs = np.einsum("ijk,j,k->i", readings, probe * root, [0.4, -0.6])
                table = stats["drives"][j]
                close(obs[0], table["initial"])
                close(table["expected_initial"], 2.0 ** (1 - power) * scale)
                close(
                    table["independent_sigma"],
                    sqrt(78 / 25 * np.sum(root**2 * probe**2)),
                )
                ratio = obs / obs[0]
                values.append(ratio)
                close(ratio, table["response"], 1e-9)
                close(ratio[2] - (2 - (1 - ratio[1])) * ratio[1] + 1, table["D"], 1e-9)
                # The step is centered at labels 0 and 1. Its sampled
                # angular response also has a direct trigonometric form.
                theta = np.arccos(np.clip(1 - lam / 18, -1, 1))
                target = np.cos(np.outer(np.arange(8) + 0.5, theta)) @ (
                    weights / np.cos(theta / 2)
                )
                close(target, stats["predicted_response"])
                close(
                    weights @ ((lam / 9 - weights @ (lam / 9)) ** 2),
                    stats["predicted_D"],
                )
            ext = (64 * values[2] - values[1]) / 63
            close(ext, stats["extrapolated"]["response"], 1e-9)
            assert np.max(abs(ext - stats["predicted_response"])) < 1e-6
            if arm == "mixed":
                assert stats["extrapolated"]["D"] > 0.01
                assert stats["extrapolated"]["one_frequency_error_3_to_8"] > 1
            else:
                assert abs(stats["extrapolated"]["D"]) < 1e-6


def test_local_control(monkeypatch):
    published = json.loads((s.HERE / "local.json").read_bytes())
    check_readings(local.report(), published)
    assert local.predict(1e-9, 2.0) is None
    assert len(published) == 6
    # Keep only the two imaginary parts on the home face. Disable
    # all imported readings, service words and preparation values.
    rows = []
    diff = {}
    for (level, arm, power, side), data, _ in s.load():
        if power != 17:
            continue
        header = json.loads(data["header"].item())
        assert 0 in header["faces"][0]
        raw = np.full_like(data["rates"], np.nan)
        raw[:, 0, 1::2] = data["rates"][:, 0, 1::2]
        rows.append(
            ((level, arm, power, side), dict(header=data["header"], rates=raw), {})
        )
        pair = level, arm
        diff[pair] = diff.get(pair, 0) + side * raw[:, 0, 1::2]
    monkeypatch.setattr(s, "load", lambda: iter(rows))
    check_readings(local.report(), published)
    for item in published:
        pair = item["level"], item["arm"]
        signal = diff[pair] @ np.array([0.4, -0.6])
        close(item["raw"], signal)
        first, second = signal[:2]
        x = 1 + second / first
        # Direct polynomial for six forecasts from labels 1 and 2.
        b = np.array(
            [
                1,
                x,
                x**2 - 1,
                x**3 - 2 * x,
                x**4 - 3 * x**2 + 1,
                x**5 - 4 * x**3 + 3 * x,
                x**6 - 5 * x**4 + 6 * x**2 - 1,
            ]
        )
        close(item["forecast"], b[1:] * second - b[:-1] * first, 1e-9)
        assert item["compatible"] == (item["arm"] != "mixed")
    for _, packet, _ in rows:
        packet["rates"][2:, 0, 1::2] = 0
    check_readings(
        [r["forecast"] for r in local.report()], [r["forecast"] for r in published]
    )
