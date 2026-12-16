"""Check the coherent branches, a withheld reply and the charge-blind control."""

import json
import numpy as np

from ... import runner
from ...dynamics import Sector
from . import coin


def test_controller_and_blind_reading():
    saved = json.loads(coin.OUT.read_text())
    assert saved == coin.report()
    assert saved["source"] == json.loads(runner.FILE.read_text())["source"]
    assert saved["source"]["home_loads_12_16_0"] == [2, 1, 0]
    honest, flux, refused = [
        saved[key]["rows"] for key in ("collar", "flux", "refused")
    ]
    assert [r[3] for r in honest] == [0, 0, 4, 5]
    assert [r[3] for r in flux] == [4, 0, 4, 0]
    assert [r[3] for r in refused] == [0] * 4
    assert [r[5] for r in honest] == [3, 3, 3, 0]
    assert [r[5] for r in flux] == [r[5] for r in refused] == [3] * 4
    assert saved["collar"]["mean_electric_change"] == "-1/48"
    for key in ("flux", "refused"):
        assert saved[key]["mean_electric_change"] == "0"


def test_coin_read_alone_preserves_unbooked_reply():
    s = Sector(((16, 12), (0, 16)), {0: 0, 12: 5, 16: 4}, (3, 3))
    a, b = (s.words.index(w) for w in ((0, 5, 4), (0, 4, 5)))
    assert s.exterior == (-3, 0, 0)
    saved = json.loads(coin.OUT.read_text())
    branches = np.zeros((2, len(s.words)))
    for x in runner.repair_terms(0, 6, 3):
        branches[x.collar[0], s.words.index((0, x.right, x.left))] = float(x.amplitude)
    np.testing.assert_array_equal(branches[:, [a, b]], [[0.5, -0.5]] * 2)
    for c, v in enumerate(branches):
        for i in (a, b):
            j = s.swaps[1, i] if c else i
            w0, _, w16 = s.words[j]
            assert [c, s.words[i][2], s.fluxes[j][0], w0, w16, s.fluxes[j][1]] in saved[
                "collar"
            ]["rows"]
        # Separate releases after just the coin read. Never apply the controller here.
        reply = sum(
            p for w, p in s.distribution(4, v * np.sqrt(2)).items() if w[0] == 5
        )
        assert abs(reply - 0.3165100241677712) < 1e-12
    sharp = sum(
        p / 2
        for i in (a, b)
        for w, p in s.distribution(4, np.eye(len(s.words))[i]).items()
        if w[0] == 5
    )
    assert abs(sharp - 0.43544783728870495) < 1e-12
