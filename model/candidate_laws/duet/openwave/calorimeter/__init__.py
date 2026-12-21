"""Compare neutral first arrivals, paid closed trips, free transfers and phase."""

from fractions import Fraction
import json
from pathlib import Path

from ...receipts import same


def verify():
    from . import arrival, chart, late, memory, meter, origin, phase_credit, phase_static

    if not __debug__:
        raise RuntimeError("Use assertions")
    forecasts = chart.collect()
    empirical = meter.verify()
    for forecast, observed in zip(
        forecasts["signed"]["probes"], empirical["contrasts"], strict=True
    ):
        assert forecast["probe"] == observed["probe"]
        assert forecast["predicted_free_pair_work"] == [
            observed["plus"],
            observed["minus"],
        ]
        assert Fraction(forecast["mean"]) == -Fraction(observed["cross"])
    assert all(r["debit"] == -1 for r in empirical["trials"])
    assert len({r["static"] for r in empirical["trials"]}) == 8
    phase = phase_static.collect()
    for name, data in (
        ("chart", forecasts),
        ("phase_credit", phase_credit.collect()),
        ("phase_static", phase),
    ):
        assert same(
            data, json.loads(Path(__file__).with_name(name + ".json").read_text())
        ), name
    return dict(
        clock=forecasts, energy=empirical, source=origin.verify(), phase=phase,
        flight=arrival.verify(), memory=memory.verify(), late=late.verify(),
    )
