"""Recompute the clipped ratio, its null bound and the reference opening arcs."""

import json

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_spindle.law import STEP
from ..hands import read as baseline
from ..relay.test_paths import Arm
from .. import response
from . import read


def static(info, tape, d):
    """Independent sequential transport under the fixed opening and other central phases."""
    obs = Arm(info, tape)
    mesh = reader.layout(info)
    np.testing.assert_array_equal(mesh.pair.T, [obs.low, obs.high])
    order = response.schedules(info, tape, mesh, obs.start)[1].argsort(axis=1)
    hands = np.tile(reader.RESET, (2, mesh.n, 1))
    values = []
    for t, delta in enumerate(d):
        pulse = reader.pulses(ports.H[mesh.port], delta / np.sqrt(12))
        if t == 0:
            base = pulse
        # Additional deterministic central phase probe. It may change signs
        # but always stays in the same pointwise probability interval.
        factor = np.exp(
            reader.Y.diagonal()[None, :] * (t * np.arange(len(base)))[:, None]
        )
        links = np.stack([base, base * factor[:, None, :]])
        hands = hands @ STEP.T
        ask = set()
        for e in order[t]:
            i, j = obs.low[e], obs.high[e]
            x = hands[:, i] @ pulse[e].T
            y = hands[:, j] @ pulse[e].conj()
            if obs.gain[t, e]:
                ask.update([i, j])
                if (obs.old_low[t, e] + obs.old_high[t, e]) % 2:
                    u = links[:, e]
                    x, y = (
                        (reader.adjoint(u) @ y[:, :, None])[:, :, 0],
                        (u @ x[:, :, None])[:, :, 0],
                    )
            hands[:, i], hands[:, j] = x, y
        for h in sorted(ask):
            a, b = abs(hands[0, h, [0, 3]])
            np.testing.assert_allclose(abs(hands[1, h, [0, 3]]), [a, b], atol=1.0e-11)
            values.append([(a - b) ** 2 / 2, (a + b) ** 2 / 2])
            hands[:, h] = reader.RESET
    return np.array(values)


def test_forecasts():
    result = json.loads((read.HERE / "signs.json").read_text())
    assert result["manifest"] == read.records.booking.digest(
        read.ROOT / "manifest.json"
    )
    pins = json.loads((read.ROOT / "manifest.json").read_text())["cases"]
    grouped = {}
    counts = []
    for key, pin in pins.items():
        info, tape, hands, receipts = read.records.receive(read.ROOT, key, pin)
        width = min(info["passes"], read.WIDTH)
        d = (tape["lo"] - tape["hi"])[:width]
        v, ask, moved = read.forecast(info, tape["lab"], d)
        p, q, lo, hi = v[:, 0], v[:, 3], v[:, 5], v[:, 6]
        if width == baseline.WIDTH:
            nominal, mask, _ = baseline.predict(info, tape["lab"], d)
            np.testing.assert_array_equal(ask, mask)
            np.testing.assert_allclose(p, nominal[:, 0], atol=1.0e-10, rtol=0)
        np.testing.assert_allclose(
            v[:, 5:], static(info, tape, d), atol=1.0e-10, rtol=0
        )
        np.testing.assert_allclose(p, v[:, 4], atol=1.0e-10, rtol=0)
        np.testing.assert_array_equal(v[~moved, 0], v[~moved, 1])
        # The one-sign expectation is affine in the unknown probability.
        # Its maximum over the envelope occurs at an endpoint.
        for b in (lo, hi):
            expectation = b * p / q + (1 - b) * (1 - p) / (1 - q)
            assert np.max(expectation) < 1 + 1.0e-10
        t, h = np.nonzero(ask)
        if key == "shuttle/L1-840003/a":
            ix = np.argmax(abs(p - q))
            assert (t[ix] + 1, h[ix]) == (12, 79) and hands[11, 79] == 1
            np.testing.assert_allclose(
                [p[ix], lo[ix], hi[ix]], [0.81867, 0.09157, 0.31687], atol=5.0e-6
            )
        use = t > 0
        y = hands[t[use], h[use]]
        z = v[use, :4]
        truth = np.where(y[:, None] > 0, z, 1 - z)
        ratios = np.log(truth[:, :1] / truth[:, 1:]).sum(axis=0)
        saved = result["cases"][key]
        np.testing.assert_allclose(
            ratios, [saved[k]["advantage"] for k in read.NAMES], atol=1.0e-8
        )
        grouped.setdefault(key.split("/")[1], []).append(ratios)
        counts.append((len(y), moved[use].sum()))
    assert len(grouped) == 16 and all(len(pair) == 2 for pair in grouped.values())
    np.testing.assert_array_equal(np.sum(counts, axis=0), [8377, 8179])
    combined = sum(np.mean(r, axis=0) for r in grouped.values())
    totals = result["summary"]["pooled"]
    np.testing.assert_allclose(
        combined, [totals[k]["advantage"] for k in read.NAMES], atol=1.0e-8
    )
    assert not result["summary"]["flagged"]
