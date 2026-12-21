"""Compare cancellation work, free phase records and a separate guided delay."""

import json
from math import log
from pathlib import Path

from ...receipts import same


def verify():
    from . import (
        alternative,
        analysis,
        carrier,
        guided,
        price_calibration,
        read,
        refusal,
        witness,
    )

    if not __debug__:
        raise RuntimeError("Use assertions")
    data = carrier.observations()
    free = analysis.verify(data)
    scales = alternative.verify(data)
    calibration = price_calibration.verify()["calibration"]
    prediction = calibration["predicted_step"]
    assert abs(prediction - carrier.BETA) < 1e-12
    control = guided.verify()
    root = Path(__file__).resolve().parent
    stop = read.archive(read.TARGET, 1)
    for name, result in (
        ("witness", witness.main()),
        ("refusal", refusal.check()),
        (
            "calibration",
            dict(controls=read.archive(read.PATH, 4), ledger=read.ledger_controls()),
        ),
        ("measured", stop),
    ):
        # The control recount has integer keys and tuples before serialization.
        assert same(
            json.loads(json.dumps(result)),
            json.loads((root / (name + ".json")).read_text()),
        )
    assert stop["sha256"] == free["sha256"]
    assert stop["counts"]["from_zero"] == free["totals"]["travelled"]
    assert stop["counts"]["full_match"] > 0
    for reading in (free["constant"], free["away_only"], control["ready"]):
        assert len(reading["bands"]) == 1
        lo, hi = reading["bands"][0]
        assert 0 < lo < prediction < hi < 2 * prediction
    assert abs(scales["upper"]["slope"] - free["upper_slope"]) < 1e-12
    assert free["comparisons"]["pooled"]["joint"]["disabled"] > log(100)
    assert scales["attempts"]["bands"]
    assert not scales["home"]["bands"] and not scales["turns"]["bands"]
    assert not control["questions"]["bands"] and control["questions"][
        "upper_log_gain"
    ] < -log(100)
    return dict(
        free=free, scales=scales, guided=control, payment=stop, calibration=calibration
    )
