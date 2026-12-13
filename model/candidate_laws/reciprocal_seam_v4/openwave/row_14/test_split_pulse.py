"""Short four-column replay and independent controls on the pulse response."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import split_pulse as m
from ...runner import check

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_four_split_inputs():
    raw = Path(m.p.__file__).with_suffix(".json").read_bytes()
    assert sha256(raw).hexdigest() == SAVED["relative_pulse_sha256"]
    baseline = json.loads(raw)["split_at_40"]
    picks = [0, 8, 9, 10]
    words, effects = m.effects(SAVED, picks)
    assert (
        SAVED["words"] == words.tolist()
        and words[0].tolist() == json.loads(raw)["split_word"]
    )
    for i, ray in zip(picks, np.eye(4), strict=True):
        check(m.rates(effects, ray), SAVED["sharp"][i])
    for j, sign in enumerate(SAVED["signs"]):
        for key, t, score in [
            ("pass64", "64", "pass_rate"),
            ("R", "64", "radius_gap"),
            ("B", "64", "broad_excess"),
            ("pass66", "66", "pass_rate"),
        ]:
            assert abs(SAVED["sharp"][0][key][j] - baseline[t][sign][score]) < 1e-12
    for x, record in zip((1, -1), SAVED["coherent_8_9"], strict=True):
        check(m.rates(effects, np.array([0, 1, x, 0]) / np.sqrt(2)), record)


def test_signs_and_ranges():
    def delta(record, key):
        a, b = record[key]
        return b - a

    assert [
        j
        for j, r in enumerate(SAVED["sharp"])
        if all(delta(r, k) > 0 for k in ("R", "B", "pass66"))
    ] == [10]
    assert min(delta(SAVED["sharp"][10], k) for k in ("R", "B", "pass66")) > 3.87e-5
    plus, minus = SAVED["coherent_8_9"]
    assert delta(plus, "pass66") > 2e-5 and delta(minus, "pass66") < -0.00016
    assert max(delta(SAVED["sharp"][i], "pass66") for i in (8, 9)) < -4e-5
    for k, (low, high, difference) in SAVED["ranges"].items():
        for row in SAVED["sharp"] + SAVED["coherent_8_9"]:
            for pair, value in zip(
                (low, high, difference), [*row[k], delta(row, k)], strict=True
            ):
                assert pair[0] - 1e-12 <= value <= pair[1] + 1e-12
    for t, top in [(64, 0.087616), (66, 0.086975)]:
        assert max(v[1] for v in SAVED["ranges"][f"pass{t}"][:2]) < top
    r = m.p.r
    bank = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())["series"][
        "64"
    ]["unfiltered"]["pass_rate"]
    p = r.a.f.recover([0] * 3 + bank[:3] + [0] * 24 + bank[3:])[3:, 3:]
    assert np.linalg.eigvalsh(p)[0] > 0.098599
