"""Thread keeps the Shuttle hand until a changed home ends on a single."""

import numpy as np

from ..unison import versions
from ..unison_shuttle import law as shuttle
from ..unison_shuttle import records

LAW = "unison_thread"


def trigger(codes):
    """One active read after three contacts, only at a changed final single."""
    return versions.load_changes(codes) & (codes[..., -1] // 3 % 3 == 1)


def _tag(log, tape, book):
    log["law"] = LAW
    book["law"] = np.array(LAW)
    return log, tape, book


def _require_thread(log, book):
    if log.get("law") != LAW or not np.array_equal(book.get("law"), LAW):
        raise ValueError("expected a Thread archive")


def simulate(level, seed, late=True):
    """Recalculate every pass under a legal service order."""
    with versions.active_reads(trigger):
        return _tag(*shuttle.simulate(level, seed, 0, late=late))


def settle(level, seed, kernel):
    """Run every forward pass through the same Collider service as Shuttle."""
    with versions.active_reads(trigger):
        return _tag(*shuttle.settle(level, seed, kernel))


def audit(log, tape, book):
    """Rebuild every commitment with the Thread mask and original seal rule."""
    _require_thread(log, book)
    with versions.active_reads(trigger):
        return versions.audit(log, tape, book)


def deliver(log, tape, book, home):
    """Check a receiver's delivered packets with the Thread active read rule."""
    _require_thread(log, book)
    with versions.active_reads(trigger):
        return records.deliver(log, tape, book, home)
