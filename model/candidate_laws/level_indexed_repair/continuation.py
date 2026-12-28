"""Fork a native bank and add external units at specified local record cuts."""

import ctypes
from collections import Counter
from collections.abc import Mapping
from dataclasses import replace
from operator import index

import numpy as np

if __package__:
    from .engine import FIELDS, Settlement, View, native
else:
    from engine import FIELDS, Settlement, View, native


def _grants(opening, grants):
    values = Counter(grants) if not isinstance(grants, Mapping) else grants
    out = Counter()
    for station, count in values.items():
        u, n = index(station), index(count)
        if not 0 <= u < opening.sink or not opening.active[u] or n < 0:
            raise ValueError("Grants need a working station and a nonnegative count")
        if n:
            out[u] = n
    return out


class ReservedSettlement(Settlement):
    """An ordinary native bank with unused external funding held by the laboratory."""

    def journal(self, h):
        # Allocation uses the cumulative budget. The observer's opening and
        # later local grants must instead describe their actual admission.
        for event in super().journal(h):
            version = event["version"]
            if version == 0:
                event["stock"] = int(self.opening_stock[h])
            elif (h, version - 1) in self.funding_log:
                event["grantsSincePrevious"] = list(self.funding_log[h, version - 1])
            yield event

    def advance(self, limit=-1, reverse=False):
        return advance_reserved(self, limit=limit, reverse=reverse)

    def save(self, path, settings):
        raise ValueError(
            "Ordinary opening checkpoints do not encode a funding programme"
        )


def reserve(parent, grants):
    """Copy an ordinary bank at a committed half-service cut, reserving extra capacity.

    A sequence lists station IDs, one per unit. A mapping gives station counts.
    Existing unspent reservations carry into the independent fork.
    """
    if hasattr(parent, "instrument") or hasattr(parent, "grants"):
        raise ValueError("Use an ordinary bank for externally scheduled continuations")
    extra = _grants(parent.a, grants)
    if int(parent.a.stock.sum()) + extra.total() > np.iinfo(np.int32).max:
        raise ValueError("Total funding exceeds the native stock range")
    budget = parent.a.stock.copy()
    for u, n in extra.items():
        budget[u] += n
    child = ReservedSettlement(replace(parent.a, stock=budget))
    child.opening_stock = getattr(parent, "opening_stock", parent.a.stock).copy()
    child.remaining = Counter(getattr(parent, "remaining", {})) + extra
    child.funding_log = dict(getattr(parent, "funding_log", {}))
    for field in FIELDS:
        if field in ("near", "priority", "start", "tape"):
            continue
        old, new = getattr(parent, field), getattr(child, field)
        if field == "front":
            for i, h in enumerate((0, parent.a.bea)):
                n = int(parent.credit[h])
                new[i, :n] = old[i, :n]
        else:
            new[:] = old
    for u in np.flatnonzero(parent.debit + parent.credit):
        n = int(parent.debit[u] + parent.credit[u])
        start = child.start[u]
        if n > child.start[u + 1] - start:
            raise ValueError("Paid prefix does not fit the expanded journal")
        child.tape[start : start + n] = parent.tape[
            parent.start[u] : parent.start[u] + n
        ]
    return child


def advance_reserved(bank, grants=(), limit=-1, reverse=False):
    """Admit only the given grants and advance with the original native service.

    A nonnegative limit counts committed half-visits. Zero funds without running.
    A negative-one limit runs to the next clearance. Repeated calls are supported.
    """
    limit = index(limit)
    if not -1 <= limit < 2**63:
        raise ValueError("Invalid work limit")
    batch = _grants(bank.a, grants)
    if any(n > bank.remaining[u] for u, n in batch.items()):
        raise ValueError("Grant exceeds the reservation at that station")
    for u, n in batch.items():
        version = int(bank.debit[u] + bank.credit[u])
        key = (u, version)
        bank.funding_log[key] = (*bank.funding_log.get(key, ()), n)
        bank.stock[u] += n
        bank.remaining[u] -= n
        if not bank.remaining[u]:
            del bank.remaining[u]
    if batch:
        bank.progress[1] = 0
    if not bank.remaining:
        return Settlement.advance(bank, limit, reverse)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    err = native().advance(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        bool(reverse),
        limit,
    )
    if err:
        raise RuntimeError(f"Service invariant failed ({err})")
    if int(bank.stock.sum()) + bank.remaining.total() != int(bank.a.stock.sum()):
        raise RuntimeError("Funding changed")
    return bank
