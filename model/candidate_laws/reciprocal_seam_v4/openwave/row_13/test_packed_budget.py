"""Full support replay in the native orthonormal basis, without path pruning."""

import json
import numpy as np

from . import packed_budget as trial
from . import packed_phase as native


def test_certificate():
    found = json.loads(trial.OUT.read_text())
    assert found == trial.receipt()
    other = json.loads(trial.prior.OUT.read_text())
    for side in "NP":
        row = found[side]
        first, second, extra, maximum, required = row["prices"]
        lines = sorted(sum(other[side]["prices"], []))
        assert lines[0] == first < 46 * found["price_scale"] < lines[1]
        assert abs(extra - max(0, second - first)) < 2
        assert abs(required - maximum + first) < 2
        assert extra > found["price_scale"] if side == "N" else extra == 0


def test_endpoint_without_pruning():
    found = json.loads(trial.OUT.read_text())
    layers = native.schedule()
    g = 27 * np.pi
    for side in "NP":
        row = found[side]
        raw, signs, launch = native.prepare(side)
        w, stride, codes, cuts = raw
        q = (cuts**2).sum(1)
        det = launch[:, :, 1].sum(0)

        def address(text):
            word = np.array([{".": 0, "C": 1, "U": 4, "D": 5}[c] for c in text])
            i = codes.searchsorted(word @ stride)
            np.testing.assert_array_equal(w[i], word)
            return i

        def active(z, layer, direction, high=None):
            edge = q.astype(float)
            for k in layer:
                other = codes.searchsorted(
                    codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
                )
                delta = (q[other] - q) / 2
                radius = np.hypot(g, delta)
                sign_at = 1 if k == high else direction
                edge += delta + g + sign_at * radius
                cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
                ranks = (w[:, :k] == 1).sum(1)
                moved = z[other]
                for r, sign in enumerate(signs):
                    group = cc & (ranks == r)
                    moved[group] = z[group] @ sign.T
                z = (
                    z - sign_at * (delta[:, None] * z + g * moved) / radius[:, None]
                ) / 2
            return edge, z

        first, need, extra, maximum, _ = np.array(row["prices"]) / found["price_scale"]
        a, low = active(launch[:, :, 1], layers[0], -1)
        assert (
            abs(a[address("." + native.proof.inputs()["words"][side] + "..")] - first)
            < 1e-10
        )
        b, candidate = active(low, layers[1], -1)
        assert np.linalg.norm(candidate[b < need - 1e-9]) < 1e-13
        assert np.linalg.norm(candidate[b > need + 1e-9]) < 1e-13
        np.testing.assert_allclose(
            np.linalg.norm(candidate) ** 2,
            row["first_switch_rate"] / trial.UNIT,
            atol=1e-13,
            rtol=0,
        )

        z = low
        for t in range(1, 16):
            edge, z = active(z, layers[t % 4], -1)
            z[edge > first + extra + 1e-9] = 0
            z *= np.exp(-1j * edge[:, None] / 108)
        j = address(row["opening"])
        assert q[j] == q.min()
        amplitude = abs(det @ z[j])
        assert amplitude > 7e-13
        np.testing.assert_allclose(
            amplitude, np.sqrt(row["opening_rate"] / trial.UNIT), rtol=1e-6, atol=0
        )
        # The same initial placement, using its odd 3-4 line, admits a
        # screened opening despite no initial bank stock. Add the zero-
        # and one-high branches *before* continuing to the next visit.
        _, z = active(launch[:, :, 1], layers[0], -1, 4)
        for t in range(1, 16):
            layer = layers[t % 4]
            joined = np.zeros_like(z)
            for high in [None, *layer]:
                edge, y = active(z, layer, -1, high)
                y[edge > first + 2 * g + 1e-9] = 0
                joined += y * np.exp(-1j * edge[:, None] / 108)
            z = joined
        np.testing.assert_allclose(
            abs(det @ z[j]) ** 2, row["zero_stock_odd"] / trial.UNIT, rtol=1e-8, atol=0
        )

        # No affordability projection between the two price comparisons.
        turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in signs]
        steps = [native.motion.gate(k, raw, turns) for k in range(11)]
        x = low[:, :, None].copy()
        for t in range(row["peak_after"]):
            x *= np.exp(-1j * q[:, None, None] / 108)
            for k in layers[t % 4]:
                steps[k](x)
        peak, amplitudes = active(x[:, :, 0], layers[1], 1)
        j = address(row["peak_check"])
        assert abs(peak[j] - maximum) < 1e-10
        np.testing.assert_allclose(
            np.linalg.norm(amplitudes[j]) ** 2,
            row["peak_rate"] / trial.UNIT,
            atol=0,
            rtol=1e-8,
        )
