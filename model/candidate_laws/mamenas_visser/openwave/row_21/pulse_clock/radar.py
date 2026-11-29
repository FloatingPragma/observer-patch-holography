"""Echo-time readings from the new clock and source-private held rods."""

from itertools import combinations

import numpy as np

from ..radar_frames import rail
from ..radar_frames.__main__ import CAL, MAIN, MOVING_ROD, events
from .trains import N, carry_bits, local_pair, read


def stops():
    requested = {(0, 0), (8, 0), (10, 0), (12, 0), (10, 6), (10, -6), (12, 4), (12, -4), (20, 0), (24, 0)}
    for event, frames in events().items():
        for name in frames:
            requested.update((t, rail.position(name, t)) for t in rail.meetings(name, event))
    return requested


def sources(rng):
    journeys = {f: carry_bits(f, -48, 48, rng) for f in rail.SPEEDS}
    rod = {offset: carry_bits("slow_east", -9, 12, rng, offset) for offset in (-20, 20)}
    anchor = {x: rng.integers(0, 2, N) for x in (-5, 0, 5)}
    registered = {}
    for event in events():
        if event[1] in anchor:
            registered[event] = anchor[event[1]], np.ones(N, bool)
    for ends in MOVING_ROD.values():
        for offset, ev in zip((-20, 20), ends, strict=True):
            registered[ev] = rod[offset][0], rod[offset][1][ev[0]]
    for frame, ev in (
        ("east", (10, 6)),
        ("west", (10, -6)),
        ("slow_east", (12, 4)),
        ("slow_west", (12, -4)),
    ):
        registered[ev] = journeys[frame][0], journeys[frame][1][ev[0]]
    return journeys, registered


def echo(event, frames, taps, journeys, source, rng):
    key, mirror = source
    result = {}
    joint = np.ones(N, bool)
    for name in frames:
        _, _, out, back = rail.light_route(name, event)
        sent = event[0] - len(out) + 1
        returned = event[0] + len(back) - 1
        left, right = taps[(sent, out[0])], taps[(returned, back[-1])]
        ok = journeys[name][1][sent].copy()
        challenge = rng.integers(0, 2, N)
        message = challenge.copy()
        outward = rail.pass_word(message, ok, out, rng)
        ok &= mirror
        reply = key ^ message
        inward = rail.pass_word(reply, ok, back, rng)
        ok &= (
            journeys[name][1][returned]
            & local_pair(left)[1]
            & local_pair(right)[1]
            & local_pair(taps[(0, 0)])[1]
        )
        recovered = challenge ^ reply
        if any(recovered[ok] != key[ok]) or not ok.any():
            raise ArithmeticError("the returned event or its two clock reads is unresolved")
        directions = [row["from_to"] for row in outward] or [row["from_to"][::-1] for row in inward]
        increasing = not directions or directions[0][1] > directions[0][0]
        readings = [
            read(t, taps[(0, 0)], mask=ok)[1] for t in ((left, right) if increasing else (right, left))
        ]
        counts = np.bincount(3 * key + np.where(ok, recovered, 2), minlength=6).reshape(2, 3)
        result[name] = {
            "signed_clock_receipts": readings,
            "event_key_by_reply_or_erasure": counts.tolist(),
            "native_emission_and_receipt_ports_on_rail": [out[0], back[-1]],
            "outward_then_return_hops": [len(outward), len(inward)],
        }
        joint &= ok
    return {"event": event, "pairs": result, "all_requested_charts": int(joint.sum())}


def analyze(held, training, how):
    from .trains import elapsed

    def pair(row, frame):
        return np.array(
            [
                elapsed((0, 0), r["serial_differences"], how)
                for r in row["pairs"][frame]["signed_clock_receipts"]
            ]
        )

    def uv(f, ev):
        return pair(held[ev], f)

    def tx(f, ev):
        u, v = uv(f, ev)
        return np.array([(u + v) / 2, (v - u) / 2])

    scales = {}
    for a, b in combinations(rail.SPEEDS, 2):
        row = training[a, b]
        factor = pair(row, b) / pair(row, a)
        errors = [
            float(np.max(np.abs(factor * uv(a, e) - uv(b, e)))) for e in MAIN if e not in (CAL, (0, 0))
        ]
        if max(errors) > 1e-10:
            raise ArithmeticError("held chart mismatch")
        scales[a + "→" + b] = {
            "factors": factor.tolist(),
            "product": float(np.prod(factor)),
            "timelike_held_Q_ratio": float(np.prod(uv(b, (12, 4))) / np.prod(uv(a, (12, 4)))),
            "held_prediction_error": max(errors),
            "held_pairs": len(errors),
        }
    rods = {}
    for f, sgn in (("east", 1), ("west", -1)):
        sep = tx(f, (11, 5 * sgn)) - tx(f, (8, 0))
        base = tx("home", (8, 5 * sgn)) - tx("home", (8, 0))
        tag = (10, 6 * sgn)
        t, x = tx("home", tag)
        local = tx(f, tag)[0]
        rods[f] = {
            "stationary_length_ratio": float(sep[1] / base[1]),
            "simultaneity": float(sep[0]),
            "relative_speed": float(x / t),
            "material_elapsed_over_radar": float(local / t),
        }
    sep = {f: tx(f, ends[1]) - tx(f, ends[0]) for f, ends in MOVING_ROD.items()}
    t, x = tx("slow_west", (12, 4))
    rods["moving_rod"] = {
        "length_ratio": float(sep["slow_west"][1] / sep["slow_east"][1]),
        "simultaneities": [float(s[0]) for s in sep.values()],
        "relative_speed": float(x / t),
    }
    speeds = {}
    for name, ev in (
        ("east", (10, 6)),
        ("west", (10, -6)),
        ("slow_east", (12, 4)),
        ("slow_west", (12, -4)),
    ):
        t, x = tx("home", ev)
        speeds[name] = {"radar_elapsed": int(t), "signed_radar_distance": int(x), "ratio": float(x / t)}
    return {"charts": scales, "rods": rods, "home_optical_velocity": speeds}


def acquire(taps, rng):
    journeys, tagged = sources(rng)

    def take(ev, frames):
        source = tagged.get(ev)
        if source is None:
            source = rng.integers(0, 2, N), np.ones(N, bool)
        return echo(ev, frames, taps, journeys, source, rng)

    held = {ev: take(ev, frames) for ev, frames in events().items()}
    train = {(a, b): take(CAL, (a, b)) for a, b in combinations(rail.SPEEDS, 2)}
    analyses = {mode: analyze(held, train, mode) for mode in ("geometric", "arithmetic")}
    for row in analyses["geometric"]["charts"].values():
        if abs(row["timelike_held_Q_ratio"] - 1) > 1e-12:
            raise ArithmeticError("nonreciprocal pulse clock")
    return {
        "held": list(held.values()),
        "calibration": {"→".join(k): r for k, r in train.items()},
    }, analyses
