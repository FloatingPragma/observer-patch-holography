from fractions import Fraction as Q
import json
import numpy as np
from . import read as r


def test_receipt():
    assert r.record() == json.loads((r.HERE / "record.json").read_bytes())


def test_matched_control():
    # Match even a field change that depends on the detector and on which
    # arm fired. Paired difference then removes it without assuming zero.
    _, _, c = r.scale.ground.setup()
    rng = np.random.default_rng(812)
    for j, n in ((51, 2), (1, 3)):
        for wait in (0, 2):
            runs = {}
            for launch in (0, 1):
                for fired in (0, 1):
                    e = rng.normal(size=len(c))
                    b = rng.normal(size=c.shape[1])
                    data = []
                    for enable in (0, 1):
                        E = e.copy()
                        B = b.copy()
                        contrast = []
                        for t in range(n + wait + 1):
                            if t == wait:
                                E[j] += enable * fired * 4
                            contrast.append(E[71])
                            B -= c.T @ E / 3
                            E += c @ B / 3
                        data.append(np.array(contrast))
                    runs[launch, fired] = data[1] - data[0]
            for launch in (0, 1):
                np.testing.assert_allclose(runs[launch, 0], 0, atol=3e-14)
                np.testing.assert_allclose(runs[launch, 1][:-1], 0, atol=3e-14)
                v = 4 * float(r.responses(c, j, 71, n)[-1])
                assert abs(runs[launch, 1][-1] - v) < 3e-14


def test_in_phase_reversal():
    _, _, c = r.scale.ground.setup()
    for j, n in ((51, 2), (1, 3)):
        f = r.responses(c, 71, j, n)
        assert f[n] == (Q(1, 81) if j == 51 else Q(-1, 729))
        d = -3 * f[n]
        assert d * f[n] < 0
        # Removing the recorded analysis phase changes the response order.
        even = np.sin(float(d) / 27) ** 2
        odd = np.sin(2 * float(d) / 27)
        assert 0 < 2 * even < abs(odd)
        assert np.sign(odd) == np.sign(float(d))
