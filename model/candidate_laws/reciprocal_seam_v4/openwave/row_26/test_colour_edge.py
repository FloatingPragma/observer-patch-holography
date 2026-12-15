"""Cross-check the entropy calculation against sharp labels and direct spectra."""

import json
import numpy as np
from . import colour_edge as m

DATA = json.loads(m.OUT.read_bytes())


def test_repeat():
    result = m.receipt()
    assert result == DATA
    assert [DATA[k]["exposure_change"] for k in "NP"] == [62105437, 80948944]


def test_ends_and_errors():
    for side in "NP":
        g, x, _ = m.launch(side)
        for a, i in enumerate((0, 9)):
            rates = DATA[side]["ends"][a]
            lo, hi = sorted(m.enclosure(rates), key=float)
            if side == "N":
                assert lo > 1.6 and hi < 3.3
            elif i == 0:
                assert lo > 3.2 and hi < 4.6
            else:
                assert lo > 1.3 and hi < 2
            p = m.ends(g, x, i)
            d = p[:, 1] - p[:, 0]
            np.testing.assert_allclose(p.sum(axis=0), 1, atol=1e-11)
            np.testing.assert_allclose(p[1], (1 + (side == "P")) * p[0], atol=1e-11)
            slope = -d @ np.log(p.mean(1))
            z = d[-1] * np.log(3)
            read = np.array(DATA[side]["cuts"][-a]["derivatives"]) / m.UNIT
            np.testing.assert_allclose([z, slope], read[[0, a + 1]], atol=2e-9, rtol=0)


def test_time_and_layout():
    for side in "NP":
        g, x, _ = m.launch(side)
        v = x.reshape(-1, 2)
        base = [m.ends(g, x, i) for i in [0, 9]]
        for layer in m.f.LAYERS:
            v = g.layer(layer) @ v
            y = v.reshape(x.shape)
            np.testing.assert_allclose(
                [m.ends(g, y, i) for i in [0, 9]], base, atol=2e-11, rtol=0
            )
            # Check both sides of the half cut under all four continuations.
            slopes = [m.slope(k) for k in m.weights(g, y, 5)]
            np.testing.assert_allclose(
                slopes,
                np.array(DATA[side]["cuts"][4]["derivatives"]) / m.UNIT,
                atol=2e-9,
                rtol=0,
            )


def test_half_cut_spectral_difference():
    g, x, _ = m.launch("P")
    blocks = list(m.slices(g.data[0], x, 5, m.frames(g)))

    def entropy(t):
        s = np.zeros(2)
        for _, dim, a in blocks:
            for j, r in enumerate([a, a.transpose(0, 2, 1)]):
                y = np.concatenate((np.sqrt(1 - t) * r[0], np.sqrt(t) * r[1]), axis=1)
                b = np.linalg.svd(y, compute_uv=False) ** 2
                good = b > 1e-26
                s[j] -= b[good] @ np.log(b[good] / dim)
        return s

    eps = 1e-4
    z, lhs, r = np.array(DATA["P"]["cuts"][4]["derivatives"]) / m.UNIT
    np.testing.assert_allclose(
        (entropy(0.5 + eps) - entropy(0.5 - eps)) / (2 * eps),
        [z + lhs, z + r],
        rtol=0,
        atol=1e-7,
    )
