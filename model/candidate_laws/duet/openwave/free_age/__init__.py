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


def checks():
    """Separate the sharp moving release, the stationary clock and the refund."""
    from . import free_gaps, returned, stop_native, stop_pencil, stop_score

    exact = stop_pencil.verify()
    native = stop_native.verify()
    assert exact["cases"] == 16 and exact["withheld_count"] == 32
    assert native["words"] == 320
    scores = stop_score.verify()
    pooled = scores["pooled"]
    gain = pooled["question"]["lower"]
    split = sum(scores[k]["question"]["lower"] for k in ("floor", "high"))
    assert split > log(100) and gain >= split
    assert scores["floor"]["question"]["bands"] and not pooled["question"]["bands"]
    gaps = free_gaps.verify()
    assert gaps["held_max_error"] < 2e-11
    paid = returned.verify()
    first, second = (paid["retry/" + k]["prob"] for k in ("HFHBI", "IFHBH"))
    base = "model/candidate_laws/duet/openwave/free_age/"
    return {
        "free_stop_clock": dict(
            status="pass",
            detail=(
                f"After a sharp 0→4 launch, nine count pairs at 4 and either detector at 7 "
                f"recover {exact['examples'][0]['step']:.4f} radians per approval and zero per wait. "
                f"All {exact['withheld_count']} withheld probabilities agree, as do "
                f"{native['words']} short histories on the full instrument."
            ),
            source=base + "FREE_STOP.md",
        ),
        "free_stop_score": dict(
            status="pass",
            detail=(
                f"On the simulated reports conditional on launch, counting approvals beats the "
                f"best constant question rate by {gain:.2f} log units, or {split:.2f} allowing "
                "a rate per price. The floor alone is inconclusive."
            ),
            source=base + "STOP_SAMPLE.md",
        ),
        "free_stationary_gaps": dict(
            status="pass",
            detail=(
                "With initial coherence supplied, three inferred frequencies predict 90 "
                "withheld tag probabilities within 2e-11 in the numerical check."
            ),
            source=base + "FREE_GAPS.md",
        ),
        "restored_refund": dict(
            status="pass",
            detail=(
                f"The same restored writing and sign allow refund probabilities {first:.6f} "
                f"and {second:.6f} on the next request. The single at 7 retains the difference."
            ),
            source=base + "RETURNED.md",
        ),
    }
