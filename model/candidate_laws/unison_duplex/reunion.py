"""Calibrate on the first standing cycle. Read later reunions by phase alone."""

import numpy as np
from ..unison_opposed.wave import E, Z, require
from ..unison_tally.meters import OPEN, OTHER


def error(k):
    return float(np.expm1(k * np.log1p(Z))) + 1.0e-10


def durations(calibration, period, measured, elapsed):
    """Integer cycle counts compatible with the endpoint phase bands."""
    choices = [
        n * period
        for n in range(elapsed // period + 1)
        if abs(measured - calibration**n) <= error(elapsed + 2) + error(2 * n)
    ]
    # All choices of the phase winding per period obey this necessary
    # condition if the clock advances continuously at its home rate.
    excludes = abs(measured**period - calibration**elapsed) > error(
        (elapsed + 2) * period
    ) + error(2 * elapsed)
    return choices, bool(excludes)


def reunions(
    lab, width, where, start, change, active, power, phase, z, near, rev, dist
):
    n = len(near)
    origins = np.flatnonzero(start)
    home = origins.copy()
    steps = []
    gain = lab[:, :, OTHER].max(0) - lab[:, :, OPEN].max(0)
    stamp = lab[where, np.arange(n), -width]
    # The first exchange is unmarked. Begin after a local calibration.
    for t, flow in enumerate(change):
        ports = flow[home].argmin(1)
        moved = flow[home, ports] < 0
        via = near[home, ports]
        transport = np.where(moved, z[t, via, rev[home, ports]], 1.0 + 0j)
        home = np.where(moved, via, home)
        full = ~active[t + 1, home]
        pure = full & (abs(power[t, home] - 1) <= E)
        steps.append((home, transport, full, pure))
    places, links, full, pure = map(np.asarray, zip(*steps))
    refs = {}
    last = {}
    for t in range(1, len(change)):
        for k in np.flatnonzero(full[t]):
            h = places[t, k]
            if (
                k in last
                and h == places[last[k], k]
                and pure[t, k]
                and pure[last[k], k]
            ):
                a = last[k]
                length, rem = divmod(int(stamp[t, h] - stamp[a, h]), int(gain[h]))
                require(rem == 0 and length > 1, "rest interval")
                ratio = phase[t, h] * phase[a, h].conjugate()
                refs.setdefault(h, {}).setdefault(k, (a, t, length, ratio))
            last[k] = t

    def compare(local):
        total = unique = positive = reject = nontrivial = ambiguous = 0
        far = 0
        best = None
        people = set()
        missing = 0
        for k in range(len(origins)):
            last = {}
            for b in np.flatnonzero(pure[:, k]):
                if b == 0:
                    continue
                h = places[b, k]
                a = last.get(h)
                last[h] = b
                if a is None:
                    continue
                path = places[a : b + 1, k]
                moved = int(np.count_nonzero(path[1:] != path[:-1]))
                if not moved:
                    continue
                # Calibrate the moving signal itself or require a distinct one at this home.
                base = next(
                    (
                        (who, r)
                        for who, r in refs.get(h, {}).items()
                        if (who == k) == local
                    ),
                    None,
                )
                if base is None or base[1][1] >= a:
                    missing += 1
                    continue
                who, (left, right, period, reference) = base
                elapsed, rem = divmod(int(stamp[b, h] - stamp[a, h]), int(gain[h]))
                require(rem == 0 and elapsed >= moved, "home clock")
                reach = int(dist[h, path].max())
                require(reach > 0, "separation")
                product = links[a + 1 : b + 1, k].prod()
                measured = phase[b, h] * (phase[a, h] * product).conjugate()
                choices, excludes = durations(reference, period, measured, elapsed)
                require(elapsed - moved in choices, "travelling clock")
                total += 1
                reject += int(excludes)
                if len(choices) != 1:
                    ambiguous += 1
                    continue
                carried = choices[0]
                unique += 1
                positive += int(carried > 0)
                require(carried**2 + 4 * reach**2 <= elapsed**2, "return bound")
                if carried and excludes:
                    nontrivial += 1
                    people.add(int(origins[k]))
                    if reach > far:
                        far = reach
                        best = dict(
                            origin=int(origins[k]),
                            reference=int(origins[who]),
                            home=int(h),
                            marks=[int(stamp[q, h]) for q in (left, right, a, b)],
                            gain=int(gain[h]),
                            period=period,
                            elapsed=elapsed,
                            carried=carried,
                            range=reach,
                            route=path.tolist(),
                            ratio=[float(measured.real), float(measured.imag)],
                            turn=[float(reference.real), float(reference.imag)],
                        )
        return dict(
            missing=missing,
            roundtrips=total,
            unique=unique,
            positive=positive,
            ambiguous=ambiguous,
            excludes=reject,
            both=nontrivial,
            origins=len(people),
            example=best,
        )

    return dict(same=compare(True), other=compare(False))
