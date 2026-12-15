"""What can transfer from a bare v4 arm and what needs an extra booking?"""

import numpy as np
from scipy.linalg import expm

from ... import cell
from ...dynamics import PHASE_DENOMINATOR
from ..native_pairs import cable
from ..work import rule
from . import words


def feeds():
    """Two strict outlets feed a relay and a single common fork on a tree."""
    data = {}
    for name, total, fields in (("outlet", 10, (0,)), ("fork", 37, (0, 3))):
        data[name] = []
        for incoming in fields:
            sent = rule.exchange(5, 0, incoming, total-incoming**2)
            if not sent.admitted or sent.reserve < 1:
                raise ValueError("Unpaid source feeder")
            undo = rule.exchange(0, 5, sent.term.flux, sent.reserve)
            if (undo.term.flux, undo.reserve) != (incoming, total-incoming**2):
                raise ValueError("The feeder has a memory")
            data[name].append([sent.term.flux, sent.reserve])
    return data


def comparison():
    """One contact and the four held stocks. Compare both complex amplitudes."""
    errors = []
    for t in (1, 2):
        columns = []
        for label in cell.LABELS:
            _, held = cell.reference(label)
            m = cable.target(label, 0)
            phase = np.dot(held, held)/PHASE_DENOMINATOR
            columns.append(expm(-1j*t*(m+phase*np.eye(2)))[:, 0])
        errors.append(float(np.linalg.norm(np.stack(columns, axis=1)-cell.route(t))))
    # The complete reference with its priced neutrals has the same five amplitudes.
    p = cable.panel()
    live = words.Book(2, 1)
    records = []
    for connected in (False, True):
        h = live.generator(0, connected=connected)
        y = expm(-2j*h.toarray())[:, live.labels[13]]
        records.append(float(abs(y)**2 @ live.occupied[:, 1]))
    return dict(amplitudes=errors, records=p["records"], residual=p["residual"],
                disconnected=records[0], connected=records[1],
                ordinary=float(abs(cell.route(2)[1, 4])**2))
