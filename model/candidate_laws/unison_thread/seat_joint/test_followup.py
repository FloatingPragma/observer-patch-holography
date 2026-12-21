"""Independent receiver checks for local inference, extended entropy and paired hands."""

from io import BytesIO
from itertools import product
import json
from math import log
from zipfile import ZipFile

import numpy as np
import pytest

from ..reading_check import check_readings
from . import local, extension, run, reach, test_phase as phase, test_joint

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_local_choices():
    result = local.report()
    assert json.dumps(result, indent=1) + "\n" == (run.HERE / "local.json").read_text()
    # Check whole sign sets with every candidate partner and winner.
    for key, setting, data in local.read.prior.packets(run.VIEW, run):
        r = result["trials"][int(key)]
        w = data["word"][2]
        earlier = int(w[242, -1])
        own, a = (earlier // 3) % 3, earlier % 3
        current = tuple(local.read.appointments(data, 3, 242))
        ca, cm, cb = data["close"][[309, 168, 170]]
        choices = set()
        assisted = set()
        for u, b, v, c in product(range(3), range(3), range(3), range(2)):
            x = (a + b + c) // 2
            delta = np.array([own - u, x - own, own - v])
            priorities = delta * [ca, cm, cb] - abs(delta) / 2
            if (
                tuple(np.array([243, 105, 254])[np.argsort(-priorities, kind="stable")])
                == current
            ):
                choices.add(x - a)
                if np.array_equal(w[[243, 254], -1] // 3 % 3, [u, v]):
                    assisted.add(x - a)
        assert r["local"] == sorted(choices)
        assert r["neighbours"] == sorted(assisted)
        assert r["actual"] in assisted
    assert result["panels"]["fresh"]["local"]["choices"] == [0, 58, 84, 50]


def test_information_and_sign():
    result = extension.report()
    check_readings(
        json.loads(json.dumps(result, allow_nan=False)),
        json.loads((run.HERE / "extension.json").read_bytes()),
    )
    assert result["cases"][1]["positive"] is None
    for i, k in enumerate((0, 4)):
        assert (
            abs(result["cases"][k]["positive"] - phase.forecasts()[2][3, 110, i])
            < 1.0e-12
        )

    # Reconstruct the distribution directly from the eight preparations.
    def excess(f):
        p = {}
        for t in result["cases"]:
            w = t["word"]
            prob = t["positive"]
            weights = {0: 1} if prob is None else {-1: 1 - prob, 1: prob}
            for z, weight in weights.items():
                p.setdefault((w, z), []).append(
                    (f if w in (0, 40) else 1 - f) * weight / 4
                )
        assert sum(map(len, p.values())) == 15
        assert abs(sum(sum(v) for v in p.values()) - 1) < 1e-12
        return sum(sum(v) * log(len(v) / sum(v)) for v in p.values())

    assert abs(excess(0.5) + result["deficit"] - log(15)) < 1.0e-12
    assert 0 < result["partial_gap"] < result["deficit"]
    assert (
        abs((excess(0.50001) - excess(0.49999)) / 0.00002 - result["derivative"])
        < 1.0e-8
    )


def test_reach():
    result = reach.report()
    assert json.dumps(result, indent=1) + "\n" == (run.HERE / "reach.json").read_text()
    angles, fire, p, _, wave, step = phase.forecasts()
    digest, _, _, seals = phase.background()
    # Vary the imposed phase in the independently propagated columns.
    differing = set(
        (int(t) + 1, int(h))
        for t, h in np.argwhere(fire & (np.ptp(p, axis=2) > 1.0e-12))
    )
    assert differing == {(4, 104), (4, 110)}
    probs = [p[fire]]
    extended = np.zeros((int(seals.max()), 320), bool)
    extended[:21] = fire
    for label in range(22, len(extended) + 1):
        wave = step @ wave
        chosen = seals == label
        extended[label - 1] = chosen
        terminal = phase.probability(wave)[chosen]
        assert np.max(np.ptp(terminal, axis=1), initial=0) < 1.0e-12
        probs.append(terminal)
    probs = np.vstack(probs)
    meta = json.loads((reach.VIEW / "manifest.json").read_bytes())
    with ZipFile(reach.VIEW / "recordings.zip") as z:
        for i in range(24):
            uniform = np.random.default_rng([test_joint.ref.SEED, 638, 188, i]).random(
                len(probs)
            )
            for j, angle in enumerate(angles):
                k = f"{10 * i + j:03}"
                assert meta["cases"][k]["common"] == digest
                with np.load(BytesIO(z.read(k + ".npz"))) as case:
                    assert (
                        abs(np.subtract(*case["offers"]) / np.sqrt(12) - angle) < 1e-12
                    )
                    assert np.array_equal(case["hand"] != 0, extended)
                    assert np.array_equal(
                        case["hand"][extended], np.where(uniform < probs[:, j], 1, -1)
                    )


def test_phase_slope_and_family_control():
    from math import comb
    from itertools import product
    from . import variation

    r = variation.report()
    check_readings(
        json.loads(json.dumps(r, allow_nan=False)),
        json.loads((run.HERE / "variation.json").read_bytes()),
    )
    k0, k1, k2 = r["positives"]
    assert [k0, k1, k2] == [10, 3, 23]

    def mass(p, k):
        return comb(128, k) * p**k * (1 - p) ** (128 - k)

    for k, (lo, hi) in zip(r["positives"], r["simultaneous"], strict=True):
        np.testing.assert_allclose(
            sum(mass(lo, m) for m in range(k, 129)), 0.0025, rtol=1e-8
        )
        np.testing.assert_allclose(
            sum(mass(hi, m) for m in range(k + 1)), 0.0025, rtol=1e-8
        )
    mi, ma = r["slope_band"]
    for v, x, y in product(*r["simultaneous"]):
        p = (2 * v + x + y) / 4
        assert 0 < p < 0.5
        assert 0 < mi <= (y - x) * log((1 - p) / p) / 8 + 1.0e-13 <= ma + 2.0e-13
    p = 2 * r["p_at_half"] - 0.5 * (r["changes"][0]["p"] + r["changes"][4]["p"])
    assert abs(p - r["p_at_half"]) < 1.0e-12
    assert r["slope"] > 0
    for row in r["changes"]:
        assert (
            abs(row["reference_surprise_change"] - r["slope"] * (row["t"] - 0.5))
            < 1.0e-12
        )
    left = sum(comb(128, k) * comb(128, k1 + k2 - k) for k in range(k1 + 1))
    assert abs(2 * 45 * left / comb(256, k1 + k2) - r["adjusted_45"]) < 1.0e-12
