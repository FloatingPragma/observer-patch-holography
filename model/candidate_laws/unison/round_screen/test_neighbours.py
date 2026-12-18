import json
from pathlib import Path
import numpy as np
from . import neighbours


def test_tail_identity():
    eta = np.linspace(0.61, 2.51, 15)
    for x in (1, 0.9):
        a = 7 / (x - np.cos(eta))
        b = 7 / (x + np.cos(eta))
        np.testing.assert_allclose(
            -np.arctanh(x * (a - b) / (a + b)), np.log(np.tan(eta / 2)), atol=1e-12
        )


def test_read_local_clocks_including_last_return():
    r = neighbours.run()
    saved = json.loads(Path(neighbours.__file__).with_suffix(".json").read_text())
    assert r["home"] == saved["home"]
    assert r["relay"] == saved["relay"]
    assert len(r["stations"]) == 25
    assert r["readings"]["phase"]["rms"] < 0.0153
    assert r["readings"]["phase"]["nonincreasing"] == 0
    assert r["readings"]["raw"]["nonincreasing"] == 74
    assert r["trips"]["radial"]["ds_rms"] > r["trips"]["radial"]["flat_rms"]
    assert r["trips"]["first_leg"]["ds_rms"] < r["trips"]["first_leg"]["flat_rms"]
    np.testing.assert_allclose(r["trips"]["back"], saved["trips"]["back"])
