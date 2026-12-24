"""Independent checks of the opening, exact wave and held reports."""
import json

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.stats import ncx2

from ..chime import ports
from . import short_wave as sw


def test_one_opening_only(monkeypatch):
    key = "L1-6092"
    info, tape, _, _ = sw.receive(sw.HERE/"records"/key)
    diff = tape["lo"]-tape["hi"]
    ref = sw.surface.read(key)
    layout = sw.reader.layout(info)
    turns = np.stack([expm(1j*ports.H[i]*v/np.sqrt(12))
                      for i, v in zip(layout.port, diff[0], strict=True)])
    expected = sw.reader.loops_and_gradient(layout, turns)[0]
    def forbid(*args, **kwargs):
        raise AssertionError("unexpected microscopic evolution")
    for method in ("replay", "hands", "drift", "loops_and_gradient"):
        monkeypatch.setattr(sw.reader, method, forbid)
    basis, args = sw.settings(info, diff[0])
    g = (2*expected[:, 1]-3*expected[:, 3])/5
    np.testing.assert_allclose(args["g0"], (g*ref["sgn"]) @ ref["V"], atol=2e-13)
    np.testing.assert_allclose(args["x0"], ref["x0"], atol=2e-13)
    np.testing.assert_allclose(args["current"], ref["j"][:24], atol=2e-13)
    with pytest.raises(ValueError, match="only one opening"):
        sw.opening(layout, basis, diff[:2])
    original = sw.trial(key)
    # Blank every withheld report, all later contrasts and the signs.
    # Retain the first contrast and the delivered transaction words.
    _, _, signs, receipts = sw.receive(sw.HERE/"records"/key)
    for col in tape.values():
        col.fill(0.)
    tape["lo"][0], tape["hi"][0] = diff[0]/2, -diff[0]/2
    monkeypatch.setattr(sw, "receive", lambda _: (info, tape, -signs, receipts))
    blank = sw.trial(key)
    p = sw.predict("wave", **args)
    scale = np.full((3, 8), np.sqrt(sw.S))
    scale[1] /= np.sqrt(basis["alpha"])
    np.testing.assert_allclose(blank["wave"], -p*scale, atol=1e-13)
    for name in sw.MODELS:
        np.testing.assert_allclose(blank[name]-blank["wave"],
                                   original[name]-original["wave"], atol=1e-13)


def test_exact_klein_gordon_and_prefix():
    info, tape, _, _ = sw.receive(sw.HERE/"records"/"L2-7093")
    _, args = sw.settings(info, tape["lo"][0]-tape["hi"][0])
    pred = sw.predict("wave", **args)
    shortened = {**args, "current": args["current"][:4]}
    np.testing.assert_array_equal(sw.predict("wave", **shortened), pred[:4])
    g0, k = args["g0"], args["k"]
    assert np.allclose(k[3:]**2, 3*k[0]**2)
    # Independent coordinate/momentum Green function with beginning jumps.
    for i in range(len(k)):
        q, p = g0[i]/k[i], 0.
        A = expm(sw.H*np.array([[0, 1], [-k[i]**2, 0]]))
        for j, impulse in enumerate(args["current"]):
            pre = p
            g = k[i]*q
            q, p = A @ np.array([q, p+impulse[i]])
            np.testing.assert_allclose(pred[j, :, i], [pre, g, p], atol=1e-13)
    frozen = sw.predict("frozen", **args)
    np.testing.assert_allclose(frozen[:, 2], np.cumsum(args["current"]-sw.H*k*g0, axis=0))
    np.testing.assert_allclose(sw.predict("no_force", **args)[:, 2],
                               np.cumsum(args["current"], axis=0))


def test_archive_and_pointwise_bound():
    result = sw.run()
    saved = json.loads((sw.HERE/"short_wave.json").read_bytes())
    for panel in ("L1", "L2", "shorter"):
        for stop, row in result[panel].items():
            old = saved[panel][stop]
            assert row["n"] == old["n"]
            assert row["chi2"] == pytest.approx(old["chi2"], abs=1e-9)
            root = row["n"]*row["upper_rms95"]**2
            assert ncx2.cdf(row["chi2"], row["n"], root) == pytest.approx(.05)
            for name, alt in row["controls"].items():
                assert alt["wave_gain"] == pytest.approx(old["controls"][name]["wave_gain"], abs=1e-9)
                assert alt["sd"]**2 == pytest.approx(2*alt["expected_if_wave"])
    assert result["L2"]["4"]["n"] == 288
    assert result["L2"]["4"]["electrical_close"]["tail"] < .05
    assert result["L2"]["8"]["tail"] < .01
