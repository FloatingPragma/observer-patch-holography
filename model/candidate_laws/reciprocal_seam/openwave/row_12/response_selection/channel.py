"""Five matched settings on a charged route and two determinant receivers."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from math import cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import measure as m

if not __debug__:
    raise RuntimeError("Run without -O for exact assertions.")

HERE = Path(__file__).resolve().parent
COUPLINGS = tuple(map(F, (-3, -1, 0, "1/13", "1/2", 1, 2, 3, 13)))
SETTINGS = ((0, 5), (1, 5), (2, 5), (3, 5), (1, 1))
STOCKS = (1, 2, 3, 4, 5)
TRIALS = 2**22
RISK = 0.01
SEED = 771036


def shared_routes(chart, trip):
    px = m.routing(chart, m.overlap(trip, (2, 4, 5)))
    py = m.routing(chart, m.overlap(trip, (5, 4, 2)))
    assert px["stations"] == py["stations"] == [8, 9, 16]
    return px["stations"], [px["routes"][0], py["routes"][1], px["routes"][2]]


def schedule(stations, routes, n):
    # A complete 4-step programme ends in an impulse. If the next starts at
    # that comparison, concatenate each holder's two closed itineraries.
    blocks = []
    for u, route in zip(stations, routes, strict=True):
        walks = [[u] for _ in range(13)]
        for i in range(n):
            for t, walk in enumerate(route):
                assert walk[0] == walk[-1] == u
                walks[t + 4 * i].extend(walk[1:])
        blocks.append(walks)
    return blocks


def idle_phase(chart, row, ops):
    """Sum each impulse against earlier measured fields, on the blank comparison arm."""
    lp = m.lp
    before = chart.zero()
    integrated = chart.zero()
    total = F(0)
    for (kick, _), (after, _) in zip(ops, row["after"], strict=True):
        total += lp.dot(kick, integrated)
        integrated = lp.add(integrated, lp.add(before, kick))
        before = m.full(after, chart.S)
    # All impulses are circulations, so this is a stronger closure check
    # than equality modulo an arbitrary gradient.
    assert not any(integrated)
    return total * lp.H / (2 * lp.KAPPA)


def replay(args, chart, trip, raw):
    stations, routes = shared_routes(chart, trip)
    phases = []
    hashes = []
    calls = 0
    histories = 0
    q = {1: raw, 2: raw, 3: raw, 4: F(0), 5: F(-3)}
    for n, ref in SETTINGS:
        trials = [[[s, ref, 0], [1, 1, 0]] for s in STOCKS]
        req = {
            "stations": stations,
            "routes": schedule(stations, routes, n),
            "trials": trials,
        }
        if raw != 1:
            req["rawColour"] = raw.as_integer_ratio()
        out = m.native(args, req)
        signals = []
        for s, case, row in zip(STOCKS, trials, out, strict=True):
            ops = m.validate(chart, case, row)
            assert len(ops) == 13 and len(row["after"]) == 13
            # The comparison arm parks both stocks. Field steps are identical.
            phase = idle_phase(chart, row, ops)
            if raw == 1 and s == 1:
                idle = [(chart.zero(), i) for i in range(13)]
                assert phase == m.fringe(chart, idle, ops)
            assert phase == n * 336 * q[s] * q[ref]
            signals.append(phase)
            calls += row["swaps"]
            histories += 1
        hashes.append([m.digest(req), m.digest(out)])
        weak, colour = sum(signals[-2:]), sum(signals[:3])
        assert colour == -raw * weak
        phases.append((weak, colour))
    return phases, {
        "checked_histories": histories,
        "native_exchange_calls": calls,
        "programme_and_replay_pairs_sha256": m.digest(hashes),
    }


def ph(t):
    return complex(cos(t), sin(t))


def mix(weak, target):
    # Rotate the basis 1,z,z^2 by z^-1. Its real and imaginary
    # coordinates then solve for the sum and difference of outer weights.
    z = weak[1]
    u = weak[target] * z.conjugate()
    a = (1 - u.real) / (1 - z.real)
    b = u.imag / z.imag
    signed = np.zeros(5)
    signed[:3] = [(a - b) / 2, 1 - a, (a + b) / 2]
    signed[target] = -1
    left = np.maximum(signed, 0)
    right = np.maximum(-signed, 0)
    left /= left.sum()
    right /= right.sum()
    assert abs((left - right) @ weak) < 1e-12
    return left, right


def matched(phases):
    weak = np.array([ph(float(w)) for w, c in phases])
    colour = np.array([ph(float(c)) for w, c in phases])
    pairs = []
    for i in (3, 4):
        a, b = mix(weak, i)
        gap = abs((a - b) @ colour)
        # A repeated weak query on the same hidden setting detects the
        # second moment. The two reports are then distinguishable.
        second = abs((a - b) @ (weak**2))
        pairs.append(
            {
                "left": a.round(10).tolist(),
                "right": b.round(10).tolist(),
                "colour_chord": round(float(gap), 10),
                "repeated_weak_chord": round(float(second), 10),
            }
        )
    return pairs, np.column_stack((weak.real, weak.imag, colour.real, colour.imag))


def finite_instrument(receivers, error, rng):
    """Simulated products of signed Ramsey bits with uniformly mixed axes."""
    gain = np.array([2, 2, 4, 4])
    p = (1 + receivers / gain) / 2
    plus = rng.binomial(TRIALS, p)
    means = gain * (2 * plus / TRIALS - 1)
    assert np.all(abs(means - receivers) <= gain * error)
    matrix = np.column_stack((np.ones(5), means))
    sigma = np.linalg.svd(matrix, compute_uv=False)
    # If response is affine in the first two readings then rank <= 3.
    noise = sqrt(5 * sum(gain**2)) * error
    return {
        "positive_counts": plus.tolist(),
        "fourth_singular_value": round(float(sigma[3]), 8),
        "excluded": bool(sigma[3] > noise),
    }


def file_sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(args):
    src = m.native(args)
    chart = m.chart_from(src)
    word, trip = m.word(chart)
    assert word["face"] == 3
    rows = []
    total = len(COUPLINGS) + 1
    settings = total * 5 * 4
    eps = sqrt(2 * log(2 * settings / RISK) / TRIALS)
    rng = np.random.Generator(np.random.PCG64(SEED))
    for raw in COUPLINGS + ("1+2pi/3024",):
        if isinstance(raw, F):
            phases, check = replay(args, chart, trip, raw)
        else:
            c = 1 + 2 * pi / 3024
            T = 3024
            phases = [(a, -c * a) for a in (0, T, 2 * T, 3 * T, -T * c / 3)]
            check = "real alias, analytic phase law"
        pairs, data = matched(phases)
        gap = [p["colour_chord"] for p in pairs]
        assert pairs[0]["repeated_weak_chord"] > 0.1
        assert (gap[0] == 0) == (raw in (-1, 0, 1, "1+2pi/3024"))
        assert (max(gap) == 0) == (raw in (-1, 0, 1))
        counts = finite_instrument(data, eps, rng)
        assert counts["excluded"] == (raw not in (-1, 0, 1))
        rows.append(
            {
                "raw_colour": str(raw),
                "replay": check,
                "weak_and_colour_phase_radians": [[str(w), str(c)] for w, c in phases]
                if isinstance(raw, F)
                else "analytic",
                "matched": pairs,
                "counts": counts,
            }
        )
    return dict(
        release="20261203-electric-seams-v1",
        **src["digests"],
        transport_receipt_sha256=file_sha(HERE / "readings.json"),
        phase_source_sha256=file_sha(Path(m.lp.__file__)),
        native_reader_sha256=file_sha(HERE / "native.mjs"),
        stations=shared_routes(chart, trip)[0],
        settings=SETTINGS,
        stock_order=STOCKS,
        detector={
            "seed": SEED,
            "quadrature_count": settings,
            "binary_repetitions_per_quadrature": TRIALS,
            "familywise_risk": RISK,
            "absolute_bit_radius": round(eps, 10),
            "fourth_singular_radius": round(sqrt(200) * eps, 10),
        },
        controls=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    body = json.dumps(run(args := parser.parse_args()), indent=2) + "\n"
    target = HERE / "channel.json"
    if args.write:
        target.write_text(body)
    elif target.read_text() != body:
        raise ValueError("Changed result")
    print(
        "Checked five determinant settings and the held programme with a colour reference."
    )
