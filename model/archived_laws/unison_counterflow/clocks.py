"""Time the moving arms from whole home marks and the complex reader."""

import numpy as np
from .node import Band, E, Z, obs, require
from .predict import timely, agree
from .forecast import METER


def carried(mu, angle, signed):
    """The positive root for the carried interval from meetings and voltage alone."""
    a2 = angle * angle
    m2 = mu * mu
    return (2 * a2 / (m2 + (m2 * m2 + signed * signed * a2).root())).root()


def driven(name, marks, unit, phase, g, h, x, t, meetings, counts, i, j):
    # No per-arm powers. Supply the encounter meter for each segment.
    # With a single segment use only the endpoint phasors when
    # a whole extra turn is impossible at the measured voltage.
    mu = METER[name]
    total = corrected = reject = unaliased = resolved = 0
    worst = 0.0
    first = None
    for s in range(2, len(x)):
        active = np.flatnonzero(counts[s] > 0.5)
        if not len(active) or not np.all(counts[s, active] == 1):
            continue
        total += 1
        elapsed = Band(0)
        duration = Band(0)
        proper = Band(0)
        uncorrected = Band(0)
        angle = Band(0)
        simple = Band(0)
        for c in active:
            voltage = (obs(g[s, c]) + obs(h[s, c])) / 2
            amount = obs(x[s, c])
            met = obs(meetings[s, c])
            if (
                len(active) == 1
                and (mu * mu + voltage * voltage / 4).root().h < np.pi - 6 * Z
            ):
                shift = phase[s] * phase[s - 1].conjugate()
                met = obs(-np.angle(shift), 6 * Z)
                unaliased += 1
            arc = carried(mu, met, voltage)
            proper += arc
            raw = met / mu
            uncorrected += (amount * amount + raw * raw).root()
            expected = (amount * amount + arc * arc).root()
            elapsed += expected
            # Independent share timer then predicts the clock phase.
            observed = obs(t[s, c])
            require(
                expected.l <= observed.h and observed.l <= expected.h, "segment clock"
            )
            length = (observed * observed - amount * amount).root()
            duration += length
            simple += mu * length
            angle += length * (mu * mu + voltage * voltage * length * length / 4).root()
        who = i[active[0]]
        if len(active) == 2:
            who = next(iter({who, j[active[0]]} & {i[active[1]], j[active[1]]}))
        d, r = divmod(int(marks[s, who] - marks[s - 1, who]), int(unit[who]))
        require(not r and elapsed.admits(d), "elapsed")
        require(proper.l <= duration.h and duration.l <= proper.h, "carried")
        measure = phase[s] * phase[s - 1].conjugate()
        require(timely(angle, measure), "corrected clock")
        corrected += int(not timely(simple, measure))
        reject += int(not uncorrected.admits(d))
        resolved += int(elapsed.width() < 0.01)
        worst = max(worst, elapsed.width())
        if first is None and not uncorrected.admits(d) and not timely(simple, measure):
            first = dict(
                home=int(who),
                marks=[int(marks[s - 1, who]), int(marks[s, who])],
                segments=len(active),
                carried=proper.values(),
                geometry=duration.values(),
                elapsed=elapsed.values(),
                plain=uncorrected.values(),
            )
    return dict(
        total=total,
        short=resolved,
        max_width=worst,
        phase_only=unaliased,
        plain_phase_misses=corrected,
        plain_time_misses=reject,
        first=first,
    )


def free(name, y, energy, phase, marks, unit, dist):
    # The free preparation guarantees no reversal. Infer the amount
    # shifted from the two endpoint addresses on each complete span.
    mu = METER[name]
    seen = {}
    reunion = None
    tone = None
    speeds = None
    tests = different = 0
    for s in range(1, len(y)):
        key = tuple((int(h), float(y[s, h])) for h in np.flatnonzero(y[s]))
        if key in seen and reunion is None:
            previous = seen[key]
            h = key[0][0]
            range_bound = (
                max(dist[h, np.flatnonzero((y[previous : s + 1] > 0).any(0))]) - 2
            )
            if range_bound > 0:
                reunion = dict(
                    home=h,
                    marks=[int(marks[a, h]) for a in [previous, s]],
                    gain=int(unit[h]),
                    separation_at_least=int(range_bound),
                    elapsed=int(s - previous),
                )
        seen[key] = s
        if s < 2:
            continue
        left, right = [set(np.flatnonzero(y[a])) for a in (s - 1, s)]
        shared = left & right
        require(shared, "shared mark")
        h = min(shared)
        require(marks[s, h] - marks[s - 1, h] == unit[h], "calibrated")
        if len(shared) == 2:
            speed = obs(abs(y[s, h] - y[s - 1, h]), 2 * E)
        else:
            speed = obs(2 - y[s, h] - y[s - 1, h], 2 * E)
        speed = speed.common(Band(0, 1))
        speeds = speed if speeds is None else speeds.common(speed)
        scale = (1 - speed * speed).root()
        shift = phase[s] * phase[s - 1].conjugate()
        require(timely(mu * scale, shift), "free phase")
        require(agree(mu / scale, energy[s], 4 * E), "free energy")
        # State the principal band. The meter alone cannot exclude extra turns.
        sample = obs(-np.angle(shift), 6 * Z)
        tone = sample if tone is None else tone.common(sample)
        different += int(not timely(mu, shift))
        tests += 1
    return dict(
        speed=speeds.values(),
        phase=tone.values(),
        tested=tests,
        exclude_rest=different,
        reunion=reunion,
    )
