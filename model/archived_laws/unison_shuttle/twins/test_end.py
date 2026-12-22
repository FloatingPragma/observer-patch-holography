"""Check the terminal detector with batch least squares on signed, sealed records."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import ncx2, chi2, norm

from ...chime import sphere
from ...unison_loom import balance
from .. import records
from . import end

ROOT = Path(__file__).parent / "sample"
PIN = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"
N = 12


def weights(s):
    """12 absolute readings and 11 changes, with unrestricted means on all 12 cuts."""
    H = np.vstack((np.eye(N), np.diff(np.eye(N), axis=0)))
    C = np.concatenate(
        (np.full((len(s), N), 3.0), (39 / 25) * s[:, None] ** 2 * np.ones((1, N - 1))),
        axis=1,
    )
    left = H.T / C[:, None, :]
    coeff = np.linalg.solve(left @ H, left)[:, -1]
    target = np.eye(N)[-1]
    np.testing.assert_allclose(coeff @ H, np.tile(target, (len(s), 1)), atol=1e-12)
    var = np.sum(coeff**2 * C, axis=1)
    # The terminal close contributes to the fitted value. It is correlated.
    np.testing.assert_allclose(3 * coeff[:, N - 1], var, atol=1e-12)
    gap = var.max() - var
    fraction = np.sqrt(np.where(gap < 1e-13, 0, gap) / (3 - var))
    mixed = coeff * (1 - fraction[:, None])
    mixed[:, N - 1] += fraction
    np.testing.assert_allclose(mixed @ H, np.tile(target, (len(s), 1)), atol=1e-12)
    np.testing.assert_allclose(np.sum(mixed**2 * C, axis=1), var.max(), atol=1e-12)
    return mixed, var.max()


def batch(info, tape, *, details=False):
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = 2 * C / abs(C).sum(axis=0)
    modes, s, _ = np.linalg.svd(B, full_matrices=False)
    assert np.sum(s > 1e-8) == 41
    modes, s = modes[:, :41], s[:41]
    np.testing.assert_allclose(D @ modes, 0, atol=1e-12)
    T = info["passes"]
    assert T >= N + 1 and info["final_loads"] == [1] * 80
    low, high = D.argmax(0), D.argmin(0)
    # Recover lower-home increments independently from the higher endpoint.
    words = sphere._codes(info).reshape(80, T, 3).astype(int)
    slot = (tape["lab"][:, high] == low[:, None]).argmax(2)
    rhs = words[high, np.arange(T)[:, None], slot]
    gain = rhs // 27 - rhs // 3 % 3
    q = 1 - np.array(info["initial_loads"])
    np.testing.assert_array_equal(D @ gain.sum(axis=0), q)
    # The gradient contribution is identical in the two arms.
    potential = np.linalg.solve((D @ D.T)[1:, 1:], q[1:])
    gradient = q[1:] @ potential / 12
    opening = (tape["lo"][1 - N :] + tape["hi"][1 - N :]) / 2
    absolute = np.vstack([opening, tape["close"][-1]])
    loops = tape["rate"][1 - N :] @ np.array([0, 0.4, 0, -0.6])
    increments = gain[1 - N :] - loops @ B.T
    coeff, var = weights(s)
    measured = np.vstack((absolute, increments)) @ modes
    combined = np.sum(coeff * measured.T, axis=1)
    if details:
        return modes, s, B, gain, gradient, coeff, combined, var
    direct = absolute[-1] @ modes
    blank = ((tape["lo"][0] + tape["hi"][0]) / 2) @ modes
    return dict(
        moves=np.count_nonzero(gain),
        gradient=gradient,
        direct=direct @ direct,
        combined=combined @ combined,
        blank=blank @ blank,
        variance=var,
    )


def load(name):
    return json.loads((ROOT.parent / name).read_bytes())


def test_terminal_arms():
    data = load("end.json")
    assert records.booking.digest(ROOT / "manifest.json") == data["manifest"] == PIN
    assert records.booking.digest(ROOT.parent / "END.md") == data["plan"]
    observed = {}
    for key, info, tape in records.cases(ROOT):
        _, case, arm = key.split("/")
        row = batch(info, tape)
        observed.setdefault(case, {})[arm] = row
        # No nonterminal closes may contribute to this detector, even if
        # those closes influence the repair ordering.
        close = tape["close"].copy()
        close[:-1] = np.nan
        live = end.final(info, dict(tape, close=close))
        for k, value in live.items():
            np.testing.assert_allclose(
                [value, data["cases"][case][arm][k]], row[k], rtol=1e-10, atol=1e-10
            )
    assert len(observed) == 16
    selected = {"more": [], "fewer": []}
    for pair in observed.values():
        x, y = pair["a"], pair["b"]
        assert x["gradient"] == y["gradient"] and x["blank"] == y["blank"]
        if x["moves"] < y["moves"]:
            x, y = y, x
        selected["more"].append(x)
        selected["fewer"].append(y)
    df = 16 * 41
    assert data["df"] == df and data["tail"] == 0.01 / 12
    blank = sum(r["blank"] for r in selected["more"]) / 3
    np.testing.assert_allclose(blank, data["blank"])
    np.testing.assert_allclose(
        data["blank_tail"], 2 * min(chi2.cdf(blank, df), chi2.sf(blank, df))
    )
    for method, test in data["tests"].items():
        for direction, rows in selected.items():
            power = test[direction]
            v = 3 if method == "direct" else rows[0]["variance"]
            score = sum(r[method] for r in rows) / v
            unit = v / 192
            np.testing.assert_allclose(
                [power["score"], power["value"]], [score, (score - df) * unit]
            )
            # Verify each endpoint by forward evaluation, allowing a lower
            # endpoint at the physical boundary when the central law fits.
            np.testing.assert_allclose(
                ncx2.cdf(score, df, power["high"] / unit), data["tail"]
            )
            probability = ncx2.sf(score, df, power["low"] / unit)
            if power["low"]:
                np.testing.assert_allclose(probability, data["tail"])
            else:
                assert probability >= data["tail"]


def test_subtractions():
    data = load("end.json")
    work = load("results.json")["pooled"]["mean"]
    for price, interval in data["work"].items():
        j = work[price]["joint"]
        assert interval["value"] == j["value"]
        for side in ("low", "high"):
            z = abs(j["value"] - interval[side]) / j["se"]
            np.testing.assert_allclose(norm.sf(z), data["tail"])
    for trial in data["tests"].values():
        for low, high in (("low", "high"), ("high", "low"), ("value", "value")):
            gap = trial["more"][low] - trial["fewer"][high]
            np.testing.assert_allclose(trial["contrast"][low], gap)
            for price, interval in data["work"].items():
                np.testing.assert_allclose(
                    trial["residual"][price][high], interval[high] - gap
                )
        for row in (trial["contrast"], *trial["residual"].values()):
            assert row["low"] < 0 < row["high"]
