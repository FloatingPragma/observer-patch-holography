"""Use two phase increments to predict the next exchange."""

import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..forecast import cast, score
from .law import PANELS, LAW, WIDTH, settings
from ..stop.read import agree, angle
from ..read import records, tracks
from ..inverse import Band, obs
from ...unison_tally.meters import require
from ...unison_opposed.wave import Z, E
from ...unison_return_field.replay import delivered


def estimate(row, L):
    u, x, y, z = (obs(row[k]) for k in (11, 6, 7, 16))
    b2 = (u - z) * (u + z)
    if b2.l <= 0:
        return None
    return L * (1 - (x * x + y * y) / b2).root()


def observed(a, b, control):
    u = complex(*a)
    v = complex(*b)
    m = min(abs(u), abs(v))
    if not control:
        require(max(abs(1 - abs(u)), abs(1 - abs(v))) <= 3 * Z, "unit visibility")
    if m < 0.10:
        return
    return obs(np.angle(v * u.conjugate()), 6 * Z / m)


def initial(vector, mass):
    P = np.array([obs(x) for x in vector])
    return np.array([(mass * mass + P @ P).root(), *P])


def spectrometer(phi, theta):
    """Only the phase increments enter the weighing."""
    if theta.l <= 0:
        return
    mass = 2 * phi / theta
    if mass.l > 0 and mass.width() <= 0.02:
        return mass


def prediction(item, before, opening, pilots, near, pair, mode, counter):
    counter["offered"] += 1
    if mode + "_m" not in item:
        return
    counter["resolved"] += 1
    mass = Band(*item[mode + "_m"])
    i, j = pair
    k = list(near[i]).index(j)
    z = initial(before[i, k, [6, 7, 16]], mass)
    forecast = cast(
        z, [], before, opening, pilots, near, pair, counter, charge=item["q"]
    )
    if forecast is None:
        return
    m = (z[0] * z[0] - z[1:] @ z[1:]).root()
    return forecast, 2 * forecast[7] / m


def check(pending, previous, actual, old_taps, new_taps, near, mode, counter):
    forecast, predicted = pending
    report = score(forecast, previous, actual, near, counter)
    i, j, k = forecast[:3]
    f, h = (i, j) if k is None else (j, k)
    a = list(near[i]).index(j)
    b = list(near[f]).index(h)
    offset = 0 if mode == "coupled" else 2
    old = old_taps[i, a, offset : offset + 2]
    new = new_taps[f, b, offset : offset + 2].copy()
    new[0] -= 2 * abs(actual[f, b, 9])
    # A fully wrong route may land on an empty or multiply occupied contact.
    if not report["valid"]:
        return report
    u = complex(*old)
    v = complex(*new)
    signal = u.conjugate() * v
    # Compare complex phases. A dim control gives no second phase reading.
    if min(abs(u), abs(v)) < 0.1:
        counter["unreadable"] += 1
        return report
    diff = abs(np.exp(1j * predicted.mid()) - signal / abs(signal))
    ok = diff <= predicted.width() / 2 + 8 * Z / min(abs(u), abs(v))
    counter["complete"] += int(ok)
    report.update(
        predicted=predicted.values(), observed=float(np.angle(signal)), clock=bool(ok)
    )
    return report


def forecasts(book, details, edges, taps, near, marks, unit):
    summary = {}
    for mode in ("coupled", "diagonal"):
        selected = set()
        c = Counter()
        first = None
        for start, (s, pair) in sorted(book.items()):
            if s >= len(edges):
                continue
            i = pair[0]
            count, rem = divmod(int(marks[s - 1, i] - marks[1, i]), int(unit[i]))
            require(rem == 0, "local mark")
            if count % 8 == 5:
                continue
            item = details[start]
            key = pair, item["q"]
            if key in selected:
                continue
            selected.add(key)
            pending = prediction(
                item,
                edges[s - 1],
                edges[s, :, :, 14],
                edges[s, :, :, 17:],
                near,
                pair,
                mode,
                c,
            )
            if pending is None:
                continue
            report = check(
                pending, edges[s - 1], edges[s], taps[s - 1], taps[s], near, mode, c
            )
            if first is None or (first["to"] is None and report["to"] is not None):
                first = dict(
                    report,
                    origin=item["start"],
                    charge=item["q"],
                    weight=item[mode + "_m"],
                    home=int(i),
                    mark=int(marks[s - 1, i]),
                )
        summary[mode] = dict(counts=dict(c), example=first)
    return summary


def calibrated(hold, after, counts):
    """Compare two advances after dividing each by its own held reading."""
    for mode in ("coupled", "diagonal"):
        if mode not in hold:
            continue
        rate = Band(*hold[mode])
        first = Band(*hold["first"])
        if rate.l <= 0 or first.l <= 0:
            continue
        for sample in after:
            if mode not in sample:
                continue
            a = Band(*sample["first"]) / first
            b = Band(*sample[mode]) / rate
            counts[mode + "_calibrated"] += 1
            counts[mode + "_agreement"] += int(agree(a, b))


def read(info, tape, name, arm):
    out, data = records(info, tape, WIDTH)
    if data is None:
        return out, {}
    edges, hits, near, marks, unit, c, _, rev, extra = data
    rows, n = hits.shape[:2]
    control = extra[:, :, :6].reshape(rows, n, 3, 2)
    taps = extra[:, :, 6:].reshape(rows, n, 3, 4)
    require(np.array_equal(taps, taps[:, near, rev]), "both")
    require(np.array_equal(control, control[:, near, rev]), "both controls")
    book, events = tracks(edges, hits, near, marks, unit, c)
    predicted = {}
    samples = []
    intervals = {}

    def weigh(label, q, s, i, j, k, l, a, b, L):
        first, second = taps[s - 1, i, k], taps[s, j, l]
        phi = angle(a, b)
        target = estimate(b, L)
        item = dict(start=[int(i), int(near[i, k]), int(marks[s - 1, i])], q=int(q))
        item["first"] = phi.values()
        for mode, offset in (("coupled", 0), ("diagonal", 2)):
            p = label + "_" + mode
            c[p] += 1
            theta = observed(
                first[offset : offset + 2], second[offset : offset + 2], offset
            )
            if theta is None:
                c[p + "_dark"] += 1
                continue
            item[mode] = theta.values()
            if target is not None:
                c[p + "_scored"] += 1
                if agree(theta, target):
                    c[p + "_match"] += 1
                if not offset:
                    require(agree(theta, target), "clock and motion")
            if theta.admits(1):
                c[p + "_rate_one"] += 1
            m = spectrometer(phi, theta)
            if m is None:
                continue
            c[p + "_resolved"] += 1
            c[p + ("_plus" if q > 0 else "_minus")] += 1
            lo, hi = intervals.get(p, (m.l, m.h))
            intervals[p] = max(lo, m.l), min(hi, m.h)
            item[mode + "_m"] = m.values()
        if target is not None:
            item["expected"] = target.values()
        return item

    for (s, (i, h)), (_, (j, k)) in book.items():
        _, _, legs, a, b = events[s, (i, h)]
        L = sum((leg[2] for leg in legs), Band(0))
        data = weigh(
            "move",
            legs[0][1],
            s,
            i,
            j,
            list(near[i]).index(h),
            list(near[j]).index(k),
            a,
            b,
            L,
        )
        predicted[(s, (i, h))] = data
    for s, i, k in np.argwhere(
        (control[:, :, :, 0] == 3) & (near > np.arange(n)[:, None])
    ):
        a, b = edges[s - 1, i, k], edges[s, i, k]
        j = near[i, k]
        if a[0] != 2 or b[0] != 1 or a[10] != 1 or b[10] != 1:
            continue
        require(s >= 2 and control[s - 1, i, k, 0] == 2, "latch")
        require(marks[s, i] - marks[s - 1, i] == unit[i], "duration")
        require(
            a[8] == b[8] and a[11] == b[11] and b[2] == 0 and a[16] == b[16] == 0,
            "stationary",
        )
        if abs(a[2]) < 0.0001:
            continue
        q = int(np.sign(a[2] * (a[14] - a[15])))
        require(abs(q) == 1 and abs(a[14] - a[15] - q * a[2]) <= 3 * E, "sign")
        item = weigh("hold", q, s, i, i, k, k, a, b, Band(1))
        key = s + 1, (i, j)
        after = []
        while key in book:
            after.append(predicted[key])
            key = book[key]
        item["after"] = after
        calibrated(item, after, c)
        samples.append(item)
    report = forecasts(book, predicted, edges, taps, near, marks, unit)
    out.update(counts=dict(c), intervals=intervals, holds=samples, forecasts=report)
    return out, {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in sys.argv[2:] or PANELS:
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (root / panel / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                name,
                fingerprint,
                "original" if fingerprint == pins[panel][name] else "different replay",
                flush=True,
            )
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAW, settings(panel), read
        ):
            print(
                name,
                key,
                a.get("intervals"),
                [m["counts"] for m in a.get("forecasts", {}).values()],
                flush=True,
            )
            data[name + key] = a
        (root / panel / "pair.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
