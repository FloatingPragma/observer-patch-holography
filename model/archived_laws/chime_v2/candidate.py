"""Chime II. One common settlement, instrument and public record."""

from ..chime import conditioning, delivery, memory, sphere, ticks
from . import NAME, audit_record, meters

TITLE = "Chime II"
ROLE = "candidate"
SUMMARY = "Fairly balance loads. Compare a thermal meter's differences and rate."
PARAMETERS = dict(phase=memory.H, mean_occupation=1, full_enrollment=True, action=1)
__all__ = ["NAME", "run"]


def observe(log, raw, counts, observer=0, number_seed=520):
    received, tape, receipt = delivery.audit(log, raw, observer)
    receipt["clock"] = ticks.verify(
        counts, len(tape["edge"]), int(tape["lag"]), len(log["faces"])
    )
    basis = conditioning.modes(received)
    fit = meters.read(received, tape, basis)
    number = audit_record.sample(fit, number_seed)
    header = audit_record.announce(log, number["initial_total"])
    return dict(
        receipt=receipt,
        header=header,
        sampler=number,
        analysis=meters.summary(received, tape, fit, basis),
    ), (received, tape, basis, fit)


def run(level=1, seed=None, meter_seed=None, observer=0, number_seed=None):
    """New settled trial with the ideal instrument and joint header sampler."""
    log = sphere.settle(level, 1801 + level if seed is None else seed)
    raw, counts = meters.acquire(log, 200 + level if meter_seed is None else meter_seed)
    result, _ = observe(
        log, raw, counts, observer, 520 + level if number_seed is None else number_seed
    )
    return dict(log=log, tape=raw, counts=counts, **result)
