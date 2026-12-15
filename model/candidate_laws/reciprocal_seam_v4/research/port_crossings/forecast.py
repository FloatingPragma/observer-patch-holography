"""Predict the difference port and terminal records from the single-stock comparison."""

from math import sqrt

from ..port_motion import handover_plan, ports

SEED = 1399
EXCHANGE = "ACBACB"
RETURN = "ACBBCA"


def predict():
    """Align the receiver axes by bearing. A and B have independent unseen partners."""
    single = handover_plan.predict_delivery()
    n = ports.bearings()
    # Joint trace distance from two ideal independent lowest lines.
    error = sqrt(2*single["tail"])+1e-8
    overlap = (1+n @ n[0])/2
    return dict(loads=single["rows"], price=single["price"], far=single["far"],
                difference=(1+overlap)/2, repeated=(1-overlap)/2, error=error)
