"""Clock and transport ratios from local occupancies on independent releases."""

from dataclasses import dataclass
from math import isfinite

from ....conversion import reciprocal, times
from ....reader import Band
from ..timing.invert import flight_tick
from ..timing.reader import local_advance, ratio


@dataclass(frozen=True)
class Record:
    tilt: tuple[float, ...]
    split: dict[int, tuple[float, ...]]
    home: tuple[float, ...]


@dataclass(frozen=True)
class Response:
    tilt: Band
    contact: dict[int, Band]
    loss: Band | None
    excess: Band | None


def read(record, error):
    if (len(record.tilt) != 15 or len(record.home) not in (0, 20) or not record.split
            or any(len(row) != 15 for row in record.split.values())):
        raise ValueError("Incomplete contrast train")
    tilt = local_advance(record.tilt, error)
    loss = None
    if record.home:
        speed = ratio(flight_tick(record.home, error, 1.), tilt)
        loss = times(speed, speed)
    excess = loss
    contact = {}
    for y, series in record.split.items():
        r = ratio(local_advance(series, error).scale(2), tilt)
        contact[y] = r
        if excess is not None:
            excess = excess-times(r, r)
    return Response(tilt, contact, loss, excess)


def pair(forward, reverse, hop):
    """Common mixing and remote over local rate, neither tick needed."""
    if not (isfinite(hop) and hop > 0):
        raise ValueError("Missing contact strength")
    return ((reciprocal(forward)+reciprocal(reverse)).scale(hop/2),
            ratio(forward, reverse))


def opposite(measured, mixing, hop):
    """Predict the reverse reading after a different contact fixes the scale."""
    if not (isfinite(hop) and hop > 0):
        raise ValueError("Missing contact strength")
    return reciprocal(mixing.scale(2/hop)-reciprocal(measured))
