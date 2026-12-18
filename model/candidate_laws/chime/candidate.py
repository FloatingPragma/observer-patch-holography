"""Standalone research candidate. Leaves the reference-model selection alone."""

from . import NAME, delivery, memory, observations, sphere

TITLE = "Chime"
ROLE = "candidate"
SUMMARY = (
    "A fair comparison of loads and monitored phase comparisons of corner memories."
)
PARAMETERS = dict(
    phase=memory.H,
    enrollment=1,
    unit_action=1,
    corners_per_home=3,
    weak_strength="h/2^L",
    comparison_rounds="(4+L)4^L",
)
__all__ = ["NAME", "run"]


def run(level=1, seed=None, meter_seed=None, observer=0):
    """Fresh complete preparation, journal transfer to a named observer and its estimate."""
    log = sphere.settle(level, 1801 + level if seed is None else seed)
    tape = memory.monitor(log, 200 + level if meter_seed is None else meter_seed)
    heard, field, receipt = delivery.audit(log, tape, observer)
    return {
        "log": log,
        "tape": tape,
        "receipt": receipt,
        "analysis": observations.primary(heard, field),
    }
