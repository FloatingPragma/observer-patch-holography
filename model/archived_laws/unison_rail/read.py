"""An electric weighing from two successive pairs of voltage readings."""

from pathlib import Path
import sys
import json
from hashlib import sha256
import numpy as np
from ..unison_tally.meters import require
from ..unison_aperture.inverse import Band, obs
from ..unison_aperture.read import records, tracks
from ..unison_aperture.forecast import cast
from ..unison_aperture.stop.read import agree, angle, electric
from ..unison_aperture.watch import law as watch, return_bounds
from ..unison_aperture.watch.read import observed, check, spectrometer
from ..unison_return_field.replay import delivered
from .law import LAW, WIDTH, PANELS, settings


def electrical(first, second):
    # A single piece cannot reverse inside a span. Orient the first
    # transfer like the second. A zero momentum on their boundary
    # is consistent with either reflection at that point.
    # Work in charge times the local orientation. No polarity is required.
    def leg(reading):
        start, end = map(obs, reading)
        return start - end, (start + end) / 2

    x, f = leg(first)
    y, g = leg(second)
    if x.admits(0) or y.admits(0) or abs(x.mid()) >= 1 or abs(y.mid()) >= 1:
        return
    if (x.h < 0) != (y.h < 0):
        x, f = -x, -f
    if (y - x).admits(0):
        return
    a = f * (1 - x * x) / 2
    b = g * (1 - y * y) / 2
    u = (a + b) / (y - x)
    if u.l <= 0:
        return
    p = x * u + a
    m2 = (u + p) * (u - p)
    if m2.l <= 0:
        return
    weight = m2.root()
    if weight.width() > 0.02:
        return
    return weight, u + g * y, p + g


def next_step(result, charge, counts, pair, previous, opening, response, near):
    # Keep only share, population, next opening drive and output preference.
    i, j = pair
    port = list(near[i]).index(j)
    sign = response[i, port]
    if abs(sign) < 1e-6:
        return
    weight, u, p = result
    z = np.array([u, Band(0), Band(0), charge * p])
    pilots = np.zeros((*response.shape, 9))
    pilots[i, port, [0, 4, 8]] = [1, np.sign(sign), np.sign(sign)]
    forecast = cast(z, [], previous, opening, pilots, near, pair, counts, charge=charge)
    if forecast is None:
        return
    return forecast, 2 * forecast[7] / weight


def launch(volts):
    # The only input is the opening and closing voltage of one whole
    # service starting from rest. One unit of charge in either direction.
    start, end = map(obs, volts)
    x = start - end
    if x.admits(0) or abs(x.mid()) >= 1:
        return
    impulse = (start + end) / 2
    weight = impulse * (1 - x * x) / (2 * x)
    if weight.l <= 0 or weight.width() > 0.02:
        return
    return weight


def recoil(mass, stopping, launch_volts, duration, q):
    """Two independent impulse readings, no moving beam or clock inputs."""
    g, h = map(obs, stopping)
    r, s = map(obs, launch_volts)
    incoming = -q * (g + h) * obs(duration) / 2
    outgoing = q * (r + s) / 2
    cost = (h * h - g * g) / 2
    gain = (r * r - s * s) / 2
    if min(mass.l, cost.l, gain.l) <= 0 or incoming.admits(0) or outgoing.admits(0):
        return

    def energy(x):
        return (mass * mass + x * x).root()

    return (
        incoming,
        outgoing,
        energy(incoming),
        energy(outgoing),
        mass + cost,
        mass + gain,
    )


def compare(before, brake, after, forecast):
    # With a reflection, reverse the observed difference before braking.
    require(abs(brake[25]) == 1, "brake")
    p = obs(before[16]) * int(brake[25])
    p2 = obs(after[16])
    u, v = obs(before[11]), obs(after[11])
    incoming, outgoing, first, second, enter, leave = forecast
    return dict(
        reversal=bool(incoming.mid() * outgoing.mid() > 0),
        distinct=bool(not agree(first, second)),
        impulses=bool(agree(p, incoming) and agree(p2, outgoing)),
        credit=bool(agree(enter, u) and agree(leave, v)),
        energies=bool(agree(first, u) and agree(second, v)),
        pin=incoming.values(),
        pout=outgoing.values(),
        ein=first.values(),
        eout=second.values(),
        observed=[float(before[11]), float(after[11])],
    )


def lift(edges, taps, near, marks, unit, events, book, control, c, add):
    best = None
    example = None
    for s, i, p in np.argwhere(
        (control[:, :, :, 0] == 3) & (near > np.arange(len(near))[:, None])
    ):
        require(s >= 2, "calibration history")
        a, b, d = edges[s - 2 : s + 1, i, p]
        if b[0] != 2 or d[0] != 1 or b[10] != 1 or d[10] != 1 or abs(b[2]) < 0.0001:
            continue
        require(
            a[10] == 1
            and b[1] == d[1] == 1
            and d[8] == b[8]
            and b[11] == d[11]
            and d[2] == 0
            and b[16] == d[16] == 0
            and d[14] == d[15],
            "held",
        )
        require(
            control[s - 1, i, p, 0] == 2 and abs(b[8] - a[8] - b[2]) <= 1.51e-6,
            "capture",
        )
        require(marks[s, i] - marks[s - 1, i] == unit[i], "calibration")
        c["holds"] += 1
        theta = observed(taps[s - 1, i, p, :2], taps[s, i, p, :2], False)
        phi = angle(b, d)
        c["rate"] += int(theta.admits(1))
        add("hold", 2 * phi)
        # Compare with an independent braking measurement. Keep no transverse input.
        brake = electric(obs(b[14]), obs(b[15]), [0.0, 0.0, a[16]], [0.0, 0.0, 0.0])
        if brake and brake[1].width() <= 0.02:
            c["braked"] += 1
            add("brake", brake[1])
            c["stopped"] += int(agree(2 * phi, brake[1]))
        j = near[i, p]
        key = (s + 1, (i, j))
        if key not in book or len(events[key][2]) != 1:
            continue
        c["released"] += 1
        q = int(np.sign(b[2] * (b[14] - b[15])))
        require(
            q == events[key][2][0][1] and abs(b[14] - b[15] - q * b[2]) < 1.51e-6,
            "polarity",
        )
        volts = edges[s + 1, i, p, 14:16]
        forecast = recoil(2 * phi, b[14:16], volts, control[s - 1, i, p, 1], q)
        if forecast is not None:
            result = compare(a, b, edges[s + 1, i, p], forecast)
            c["kicks"] += 1
            for field in ("energies", "impulses", "credit", "reversal", "distinct"):
                c[field] += int(result[field])
            ok = result["energies"] and result["credit"] and result["impulses"]
            c["joint"] += int(ok)
            if result["reversal"] and result["distinct"]:
                c["opposite"] += 1
                c["success"] += int(ok)
                if q < 0 and example is None:
                    example = dict(
                        home=int(i),
                        peer=int(j),
                        mark=int(marks[s, i]),
                        **result,
                        rest=(2 * phi).values()
                    )
        weight = launch(volts)
        if weight is None:
            continue
        c["weighed"] += 1
        c["negative_launch"] += int(q < 0)
        add("launch", weight)
        c["recovered"] += int(agree(2 * phi, weight))
        if not brake or brake[1].width() > 0.02:
            continue
        c["three"] += 1
        c["common"] += int(
            max(2 * phi.l, brake[1].l, weight.l) <= min(2 * phi.h, brake[1].h, weight.h)
        )
        # Calibrate the clocks at rest on the same charge. Accumulate the
        # whole unambiguous chain that follows its release.
        t = u = v = Band(0)
        passed = through = 0
        while key in book:
            tick, (f, g) = key
            next_key = book[key]
            h, k = next_key[1]
            _, _, legs, old, new = events[key]
            require(legs[0][1] == q, "continued sign")
            t += sum(leg[2] for leg in legs)
            u += angle(old, new) / phi
            v += (
                observed(
                    taps[tick - 1, f, list(near[f]).index(g), :2],
                    taps[tick, h, list(near[h]).index(k), :2],
                    False,
                )
                / theta
            )
            passed += 1
            through += int(len(legs) == 2)
            key = next_key
        c["chains"] += 1
        c["match"] += int(max(t.l, u.l, v.l) <= min(t.h, u.h, v.h))
        # Show the longest resolved negative track, even on a mismatch.
        if q < 0 and (best is None or passed > best["spans"]):
            best = dict(
                home=int(i),
                other=int(j),
                mark=int(marks[s, i]),
                volts=volts.tolist(),
                inertia=weight.values(),
                braking=brake[1].values(),
                held=(2 * phi).values(),
                spans=passed,
                cross=through,
                guide=t.values(),
                first=u.values(),
                second=v.values(),
                end=list(map(int, key[1])),
            )
    return best, example


def read(info, tape, name, arm):
    if arm != "axial":
        return {}, {}
    returns = return_bounds.read(info, tape, name, arm)[0]
    out, data = records(info, tape, WIDTH)
    out["returns"] = returns["counts"]
    if data is None:
        return out, {}
    edges, hits, near, marks, unit, c, _, rev, extra = data
    rows, n = hits.shape[:2]
    control = extra[:, :, :6].reshape(rows, n, 3, 2)
    taps = extra[:, :, 6:].reshape(rows, n, 3, 4)
    require(np.array_equal(control, control[:, near, rev]), "brake readings")
    require(np.array_equal(taps, taps[:, near, rev]), "both")
    book, events = tracks(edges, hits, near, marks, unit, c)
    chosen = set()
    bounds = {}
    example = None

    def add(key, interval):
        lower, upper = bounds.get(key, interval.values())
        bounds[key] = max(lower, interval.l), min(upper, interval.h)

    for start, follow in sorted(book.items()):
        s, (i, h) = start
        j, k = follow[1]
        _, _, legs, a, b = events[start]
        distance = sum(leg[2] for leg in legs)
        p = list(near[i]).index(h)
        r = list(near[j]).index(k)
        theta = observed(taps[s - 1, i, p, :2], taps[s, j, r, :2], False)
        phi = angle(a, b)
        c["guide"] += int(agree(theta, distance))
        c["span"] += 1
        spectrum = spectrometer(phi, theta)
        if spectrum:
            add("ratio", spectrum)
        if follow not in book or len(legs) != 1 or len(events[follow][2]) != 1:
            continue
        _, _, later, _, _ = events[follow]
        q = later[0][1]
        require(q == legs[0][1] and i == j and h == k, "same sign and port")
        c["pairs"] += 1
        volts = edges[s : s + 2, i, p, 14:16]
        result = electrical(*volts)
        if result is not None:
            c["known"] += 1
            if q < 0:
                c["negative"] += 1
            add("voltage", result[0])
            c["overlap"] += int(spectrum is not None and agree(result[0], spectrum))
        # Skip marks where the brake could be armed. No future resolution cut.
        t = s + 2
        if t >= rows:
            continue
        count, rem = divmod(int(marks[t - 1, i] - marks[1, i]), int(unit[i]))
        require(not rem, "unit")
        key = i, h, q
        if count % 8 == 5 or key in chosen:
            continue
        chosen.add(key)
        c["offered"] += 1
        if result is None:
            continue
        c["resolved"] += 1
        previous = np.full_like(edges[t - 1], np.nan)
        previous[:, :, [8, 10]] = edges[t - 1][:, :, [8, 10]]
        pending = next_step(
            result, q, c, (i, h), previous, edges[t, :, :, 14], edges[t, :, :, 25], near
        )
        if pending is None:
            continue
        report = check(
            pending, edges[t - 1], edges[t], taps[t - 1], taps[t], near, "coupled", c
        )
        if example is None or (
            report["to"] is not None and example["to"] is None and q < 0
        ):
            example = dict(
                report,
                origin=[int(i), int(h)],
                mark=int(marks[s - 1, i]),
                q=int(q),
                volts=volts.tolist(),
                weight=result[0].values(),
            )
    out["lift"], out["recoil"] = lift(
        edges, taps, near, marks, unit, events, book, control, c, add
    )
    out.update(counts=dict(c), bounds=bounds, example=example)
    return out, {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    mode = sys.argv[2]
    require(mode in ("aperture", "rail"), "arm")
    is_control = mode == "aperture"
    pins = Path(watch.__file__ if is_control else __file__).with_name("manifests.json")
    hashes = json.loads(pins.read_bytes())
    for panel in sys.argv[3:] or PANELS:
        summary = {}
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (root / panel / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                mode,
                name,
                fingerprint,
                (
                    "original"
                    if fingerprint == hashes[panel][name]
                    else "different replay"
                ),
                flush=True,
            )
        cfg = watch.settings if is_control else settings
        for name, key, spec, a, b in delivered(
            root / panel, watch.LAW if is_control else LAW, cfg(panel), read
        ):
            if spec["arm"] != "axial":
                continue
            summary[name + key] = a
            print(name, key, a.get("bounds"), a.get("counts"), flush=True)
        (root / panel / "released.json").write_text(
            json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
