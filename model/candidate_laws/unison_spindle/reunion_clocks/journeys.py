"""Two chains of detector reads between a departure and its first recorded return."""
from collections import Counter

import numpy as np

from ...chime import sphere
from .. import charge_survey, charged_flight
from ..registration import terminal
from ..return_clock import revisit, routes


def select(info, mask):
    """Use only the transaction words and the firing pattern, with a backward check."""
    n = min(len(mask), terminal.WIDTH)
    traces, _ = charged_flight.traces(info, mask)
    observations = traces[traces['write'] <= n]
    by_opening = {(r['write']-1, r['origin']):i for i, r in enumerate(observations)}
    if len(by_opening) != len(observations):
        raise ValueError('reused opening')
    touched = charge_survey.meeting_mask(info)
    words = sphere._codes(info).reshape(mask.shape[1], -1, 3).astype(int)
    trips = charge_survey.journeys(info, mask)
    counts = Counter(first_returns=len(trips), late=0, tied=0, conflict=0, retained=0)
    owner = np.zeros(mask[:n].shape, dtype=int)
    roles = np.zeros(len(observations), dtype=int)
    selected = []
    # The departure label in charge_survey is the first occupation of home.
    for q, start, end, path in sorted(trips, key=lambda a:(a[2], a[1], a[3][0])):
        if end > n:
            counts['late'] += 1
            continue
        if touched[np.arange(start, end), path].any():
            counts['tied'] += 1
            continue
        home = path[0]
        steps = []
        for t, here in enumerate([*path[1:], home], start):
            row = by_opening.get((t, path[t-start]))
            hops = 0 if row is None else observations[row]['hops']
            steps.append(routes.Step(here, hops, bool(mask[t, here]), None, None))
        trip = routes.Trip(start, home, end, q, False, steps)
        revisit.walk(info, words, trip)
        first = start+path.count(home)
        away = path[first-start:]
        t = np.arange(first, end)
        if not len(t) or home in away or not np.all(mask[first-1, [home, away[0]]]):
            raise ValueError('missing departure reset')
        if owner[t, home].any() or owner[t, away].any():
            counts['conflict'] += 1
            continue
        owner[t, home], owner[t, away] = q, 2*q
        selected.append((q, first, end, home, away))
        counts['retained'] += 1
    # A hand can move on its final report. Its *free* turns were all
    # at its opening address. A reset is required at every crossing.
    seen = np.zeros_like(owner)
    for i, row in enumerate(observations):
        hi, address = row['write'], row['origin']
        lo = hi-row['age']
        roles[i] = owner[hi-1, address]
        if not roles[i]:
            continue
        if (lo < 0 or seen[lo:hi, address].any()
                or not np.all(owner[lo:hi, address] == roles[i])):
            raise ValueError('reset interval crosses a path boundary')
        if abs(roles[i]) == 2 and row['opening'] != np.sign(roles[i]):
            raise ValueError('wrong traveller')
        seen[lo:hi, address] = roles[i]
    if not np.array_equal(seen, owner):
        raise ValueError('missing or duplicated turn')
    return selected, roles, owner, counts
