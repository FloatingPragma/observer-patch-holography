"""Cross-check detector-derived charge paths on the unforced Arc campaign."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import xlogy
from scipy.stats import binomtest

from .... import charge_modes, charge_paths as cp
from ... import geometry, law
from . import archive, charge_choice, flight, restoring


def estimate(tape, g, pin, start, signal):
    """One linear charge estimate with shared-meter and temporal covariance."""
    h, s = law.H, law.S
    norm = float(signal.multiply(signal).sum())
    if not norm:
        return None
    rate = tape["rate"]
    previous = slice(start-1, -1)
    side = signal @ g.T
    value = (signal.multiply(rate[start:, :, 1]-rate[previous, :, 1]).sum()
             + h*side.multiply(tape["close"][previous]).sum()
             + h*pin*signal.multiply(rate[previous, :, 2]).sum())
    overlap = signal[:-1].multiply(signal[1:]).sum()
    variance = (norm-overlap)/s + (h*h/s+s/2)*(side.multiply(side).sum()+pin**2*norm)
    return dict(value=float(value/norm), error=float(np.sqrt(variance)/norm),
                sensitivity=norm, readings=int(signal.count_nonzero()))


def measure(tape, g, pin, start, flux, events):
    """Use only corners untouched by any transfer outside this segment."""
    t, e, direction, _, _ = np.array(events).T
    path = csr_matrix((direction, (t, e)), shape=flux.shape, dtype=float)
    outside = abs(csr_matrix(flux))-abs(path)
    busy = outside @ abs(g)
    signal = path @ g
    signal -= signal.multiply(busy.sign())
    signal.data[np.abs(signal.data) < 1e-12] = 0.
    signal.eliminate_zeros()
    # Omit the middle write between the halves to avoid sharing a rate.
    when = np.arange(len(flux))[:, None]
    cut = t[len(t)//2]
    first, last = events[0], events[-1]
    return dict(moves=len(events), first=[start+1+first[0], first[1], first[3]],
                last=[start+1+last[0], last[1], last[4]], cut=int(start+1+cut),
                all=estimate(tape, g, pin, start, signal),
                early=estimate(tape, g, pin, start, signal.multiply(when < cut).tocsr()),
                late=estimate(tape, g, pin, start, signal.multiply(when > cut).tocsr()))


def hand_angle(gaps, homes, plus):
    """The two quadratures at gap one identify a turn modulo complete cycles."""
    boxes, counts = [], []
    for side in (0, 1):
        chosen = (gaps == 1) & (homes % 2 == side)
        total = int(chosen.sum())
        hits = int(np.sum(plus[chosen] != side))
        counts.append([hits, total])
        if total:
            interval = binomtest(hits, total).proportion_ci(1-.05/80)
            boxes.append([2*interval.low-1, 2*interval.high-1])
    out = dict(counts=counts)
    if len(boxes) == 2 and np.min(boxes) > 0:
        (x, X), (y, Y) = boxes
        out["radians"] = [float(np.arctan2(y, X)), float(np.arctan2(Y, x))]
    return out


def clocks(hands, start, events):
    """Separate the local departure readings from the signs at arrival."""
    t, _, _, src, dst = np.array(events).T
    t += start
    dates, first, hops = np.unique(t, return_index=True, return_counts=True)
    if len(dates) < 2:
        return None
    opened = src[first[1:]]
    closed = dst[(first+hops-1)[1:]]
    if not np.array_equal(opened, dst[first[1:]-1]):
        raise ValueError("broken segment")
    gap = np.diff(dates)
    origin, arrival = dates[:-1], dates[1:]
    if not np.all(hands[origin, opened]*hands[arrival, opened]*hands[arrival, closed]):
        raise ValueError("missing local sign")
    prev = np.maximum.accumulate(np.where(hands != 0, np.arange(len(hands))[:, None], -1), axis=0)
    if not np.array_equal(prev[arrival-1, opened], origin):
        raise ValueError("intervening reset")
    phase = hand_angle(gap, opened, hands[arrival, opened] > 0)
    age = arrival-prev[arrival-1, closed]
    plus = hands[arrival, closed] > 0
    # Positive normalized forecast even where the ideal hand is deterministic.
    mean = np.where(closed % 2, -np.sin(age*np.pi/6), np.cos(age*np.pi/6))
    local = np.log((1+np.where(plus, .99*mean, -.99*mean))/2).sum()
    groups = np.column_stack([gap, hops[1:], opened % 2, closed % 2])
    _, index = np.unique(groups, axis=0, return_inverse=True)
    size = np.bincount(index)
    wins = np.bincount(index, weights=plus)
    best = (xlogy(wins, wins/size)+xlogy(size-wins, 1-wins/size)).sum()
    return dict(intervals=len(gap), labels=int(gap.sum()), phase=phase, groups=len(size),
                log_gain=float(local-best))


def aliases(contacts, initial, fired, bits, flags):
    """After unblinding, change one opening while keeping every flag and vote."""
    n = len(initial)
    q = np.tile(np.asarray(initial), (3*n+1, 1))
    q[1+np.arange(3*n), np.arange(3*n)//3] = np.arange(3*n) % 3
    a, b = contacts[:2]
    sequence = cp.order(contacts)

    def reports():
        return (q == 0).any(axis=1).astype(int)+2*(q == 2).any(axis=1)

    keep = reports() == flags[0]
    for k, ask in enumerate(fired):
        activity = np.zeros_like(q, bool)
        for e in sequence:
            i, j = a[e], b[e]
            total = q[:, i]+q[:, j]
            z = (total+bits[k, e])//2
            changed = z != q[:, i]
            activity[:, i] |= changed
            activity[:, j] |= changed
            q[:, i], q[:, j] = z, total-z
        keep &= (activity == ask).all(axis=1) & (reports() == flags[k+1])
    return [dict(home=int((i-1)//3), load=int((i-1) % 3),
                 differs=np.flatnonzero(q[0] != q[i]).tolist())
            for i in np.flatnonzero(keep & (q != q[0]).any(axis=1))]


def compare(info, tape, hands, reference):
    if np.any(tape['rate'][:, :, 3]):
        raise ValueError('requires an unforced history')
    contacts = charge_modes.contacts(info)
    unresolved, record = cp.decode(contacts, hands != 0,
                                    lambda k, e: tape["lo"][k, e] > tape["hi"][k, e])
    start = len(unresolved)
    result = dict(unresolved=unresolved, writes=len(hands)-start)
    if record is None:
        if len(hands) <= 3 and hands.shape[1] <= 80:
            result["aliases"] = aliases(contacts, info["initial_loads"], hands != 0,
                                        tape["lo"] > tape["hi"], info["stop_flags"])
        return result
    path, flux, queries = record
    segments, losses, meetings, possible = cp.tracks(contacts, path[0], flux)
    if not np.array_equal(flux, reference[start:]):
        raise ValueError("unmatched transfer")
    words = charge_modes.sphere._codes(info).reshape(path.shape[1], -1, 3)
    held = words[:, start-1:, 2].T//3 % 3
    if not np.array_equal(path, held):
        raise ValueError("unmatched location")
    result["forecast"] = cp.forecast(charge_modes.stages(info), path[:-1], held[1:])
    result.update(moves=sum(map(len, segments.values())), losses=losses,
                  meetings=meetings, queries=len(queries), survivors=len(possible),
                  unique=sum(len(origins) == 1 for origins in possible.values()))
    chart = geometry.chart(info["faces"])
    g = restoring.matrix(chart)
    pin = np.sqrt(1.5)/(2*chart.radius)
    for mark, name in ((-1, "vacancy"), (1, "double")):
        options = [v for (m, _), v in segments.items() if m == mark]
        if options:
            longest = max(options, key=len)
            result[name] = measure(tape, g, pin, start, flux, longest)
            result[name]["clocks"] = clocks(hands, start, longest)
    return result


def panel(root, level, seed):
    info, tape, flux, hands, pin = charge_choice.delivered(root, level, seed)
    result = compare(info, tape, hands, flux)
    site = info["faces"][0][0]
    quiet = tape["rate"][0, site, 1]
    del tape, flux
    # archive.reports binds the complete home journal to the pulse
    # manifest. Independently require the pulse receipts and hand signs.
    faces, bundle, signs, pulse = flight.delivery(Path(root), level, seed)
    if (faces != info["faces"] or not np.array_equal(signs, hands)
            or pulse["receivers"] != pin["receivers"] or pulse["writes"] != pin["writes"]):
        raise ValueError("unmatched pulse")
    drive = bundle[..., 3]
    if np.count_nonzero(drive) != 1 or drive[0, site] <= 0:
        raise ValueError("expected one launch")
    control = dict(pin=pulse, site=site, drive=float(drive[0, site]),
                   gain=float((bundle[0, site, 1]-quiet)/drive[0, site]))
    return dict(pin=pin, control=control, **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive")
    args = parser.parse_args()
    for level, seed in archive.RUNS:
        print(json.dumps(panel(args.archive, level, seed), allow_nan=False), flush=True)
