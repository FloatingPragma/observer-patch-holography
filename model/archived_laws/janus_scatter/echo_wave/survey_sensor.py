"""Identify the switches from the actual words, then strip out the envelopes."""
from typing import NamedTuple

import numpy as np

from .detector import second, unpack, verdict
from .law import SURVEY


class Log(NamedTuple):
    when: np.ndarray
    x: np.ndarray
    routes: np.ndarray
    switches: np.ndarray
    fresh: np.ndarray
    sent: np.ndarray


def _odd(y):
    # Three cyclic slots, or 3 for unanimity.
    different = y != np.roll(y, 1, axis=2)
    only = different & np.roll(different, -1, axis=2)
    return np.where(only.any(axis=2), only.argmax(axis=2), 3)


def _at(values, slots):
    return np.take_along_axis(values, slots[:, :, None, :], axis=2)[:, :, 0]


def read(pages, edge, arm):
    """Address by author from matched copies. No fitted or hidden steering label."""
    if arm not in SURVEY:
        raise ValueError("Unknown survey setting")
    size, m, length = pages.shape
    n, t = m//3, (length-1)//3

    def triples(data):
        return data.reshape(size, n, 3, t)

    # A home receives the page at its own slot. Its authored page is
    # read at the corresponding slot on the opposite end of the contact.
    prior = pages[:, :, :-1:3]
    initial = triples(verdict(prior))
    k = _odd(triples(second(prior[:, edge])))
    k = np.where(k == 3, _odd(triples(second(prior))), k) % 3
    away = pages[:, edge, 1::3]
    echo = pages[:, edge, 2::3]
    y, z = triples(second(away)), triples(second(echo))
    failed = triples(verdict(echo)) != initial
    reflect = _at(failed & (y == z), k)
    routes = np.where(reflect, 0, _at(y, k))
    switches = _at(y, (k+1) % 3)

    # Home h's contact 0, first answer from its neighbour.
    when = np.where(second(pages[:, ::3, 1]) > 0, 2, 3)
    r = np.arange(1, t+1)
    choose = when[:, :, None] == r
    mask = np.stack((switches, _at(z, (k+1) % 3), _at(y, (k+2) % 3)), axis=2)
    reflect_sign = np.where((arm == "live") & np.isin(r, (4, 5)), switches, -1)
    source = (np.arange(3)[None, None, :, None]-routes[:, :, None, :]) % 3
    base = np.take_along_axis(initial, source, axis=2)
    base *= np.where(reflect, reflect_sign, 1)[:, :, None, :]
    proposal = base*mask
    x = (proposal*choose[:, :, None, :]).sum(axis=3).reshape(size, m)
    expected = np.where((arm != "sham") & choose[:, :, None, :], proposal, base)
    sent = verdict(pages[:, edge, 3::3])
    if not np.array_equal(expected, triples(sent)):
        raise ValueError("Departure disagrees with the received comparisons")

    def index(values):
        return np.pad(values, ((0, 0), (0, 0), (1, 0)))

    return Log(when, x, index(routes), index(switches), index(verdict(away)), index(sent))


def matched(raw, edge):
    live, fixed, sham = [unpack(part, edge) for part in raw.transpose(1, 0, 2, 3)]
    for other in (fixed, sham):
        if np.any((live ^ other) & 2) or np.any(live[:, :, :6] != other[:, :, :6]):
            raise ValueError("Unmatched preparation or second signs")
    if np.any(live[:, :, :12] != fixed[:, :, :12]):
        raise ValueError("The reflector changed an earlier reading")
    logs = [read(p, edge, arm) for p, arm in zip((live, fixed, sham), SURVEY, strict=True)]
    if any(np.any(logs[0].routes != log.routes) for log in logs[1:]):
        raise ValueError("Unmatched routes")
    return logs
