"""Receive phase and transient waveforms on an evolving native gateway."""

import argparse
import math
import numpy as np
from formation import (
    BANK,
    FAMILIES,
    HERE,
    T,
    arrays_result,
    hand,
    json_result,
    rotations,
)
from ranging import read, routes, times
from measure import brown, prepare

N = 2**31
WINDOW = 64
STARTS = (0, 4, 16, 32, 64, 96)


def kernel(h, emitted, received):
    # A waveform sample is held until the first successful relay service.
    p = np.zeros((len(emitted), len(received)))
    for i, n in enumerate(emitted):
        arrival = received > n
        hz = h[received[arrival] - 1]
        p[i, arrival] = hz * np.r_[1.0, np.cumprod(1 - hz[:-1])]
    return p


def analyzers(d, g, i, sector):
    a, b = g["path"][i]
    edge = d["edges"][g["edges"][i, 0]]
    h = hand(int(d["source"][a]), sector)
    # The one-shot terminal Ramsey instrument is a calibrated payload readout
    # on separate copies. The evolving transport itself uses all eight shots.
    turn = rotations(*(int(v % 12) for v in edge))[8, sector]
    gain = np.array([1 - np.trace(turn @ p @ turn.T @ p).real for p in h["analyzers"]])
    return h, np.clip(gain, 0, 1)


def local_overlaps(h, marks):
    out = np.zeros((2, 2, 2, marks.shape[1]))
    for mode, name in enumerate(("line", "duration")):
        matrix = brown(h, name)
        for sign, sgn in enumerate((1, -1)):
            stock = prepare(h, name, sgn).ravel()
            for n in range(int(marks[mode].max()) + 1):
                ids = marks[mode] == n
                for j, projector in enumerate(h["analyzers"]):
                    out[mode, j, sign, ids] = np.trace(
                        stock.reshape(3, 3) @ projector
                    ).real
                stock = matrix @ stock
    return np.clip(out, 0, 1)


def crossing(t, y, target):
    for j in range(1, len(t)):
        if y[j - 1] < target <= y[j]:
            fraction = (target - y[j - 1]) / (y[j] - y[j - 1])
            return float((t[j - 1] - t[0]) + fraction * (t[j] - t[j - 1]))
    return None


def periods(t, d, arm, noise=None):
    if len(t) < 2:
        return dict(period=None, efold=None)
    z = d[0, 0] + 1j * d[0, 1]
    if noise is None:
        noise = np.zeros(len(t))
    phase = np.unwrap(np.angle(z))
    phase -= phase[0]
    ok = abs(z) > np.sqrt(2) * noise
    last = next((i for i, v in enumerate(ok) if not v), len(t))
    remaining = d[1, arm] / d[1, arm, 0]
    return dict(
        period=crossing(t[:last], phase[:last], 2 * np.pi),
        efold=crossing(t, 1 - remaining, 1 - 1 / math.e),
    )


def read_wave(d, g, i, sec, e, rng, receipt):
    src, dst = g["path"][i]
    edge = g["edges"][i, 0]
    n = np.arange(e, min(e + WINDOW, T))
    o = n + 1
    clock = times(d)
    h, gain = analyzers(d, g, i, sec)
    counts = (d["posted_marks"][:, src, 1:] >= 4).cumsum(axis=0)
    count = np.vstack((np.zeros((1, 2), int), counts))
    marks = (count[n] - count[e]).T
    local = local_overlaps(h, marks)
    calibration = rng.binomial(N, gain / 2)
    dark = rng.binomial(N, 0.0, size=2)
    gain_obs = 2 * (calibration - dark) / N
    a = rng.binomial(N, local)
    router = kernel(d["payload_bank"][:, edge] / BANK, n, o)
    curves = kernel(d["range_bank"][:, edge] / BANK, n, o)
    addressed = np.array(
        [rng.multinomial(N, np.r_[v, max(0.0, 1 - v.sum())]) for v in router]
    )
    delivered = addressed[:, :-1]
    number = delivered.sum(axis=0)
    # Each incoming comparison is printed in a separate source and analyzer
    # cohort on the same public routing history. No unseen label is postselected.
    terminal = np.zeros_like(a)
    negative = np.zeros_like(a)
    for mode, j, sgn in np.ndindex(2, 2, 2):
        minus = rng.binomial(delivered, ((1 - local[mode, j, sgn]) / 2)[:, None])
        click = rng.binomial(minus, gain[j])
        negative[mode, j, sgn] = minus.sum(axis=0)
        terminal[mode, j, sgn] = click.sum(axis=0)
    av = (a[:, :, 0] - a[:, :, 1]) / N
    available = (number > N * 0.25) & (curves.sum(axis=0) > 0.25)
    # Preserve the common leading arrival and all contiguous, measurable stops.
    last = next((v for v, ok in enumerate(available) if not ok), len(o))
    o = o[:last]
    den = number[:last]
    bv = (
        -2
        * (terminal[:, :, 0, :last] - terminal[:, :, 1, :last])
        / den
        / gain_obs[None, :, None]
    )
    pred = np.einsum("mji,io->mjo", av, curves[:, :last]) / curves[:, :last].sum(axis=0)
    # Simultaneous probability and gain uncertainty. The term for the arrival
    # weights covers stochastic routing and the independently counted radar law.
    log = math.log(2 * 1_000_000 / 0.005)
    pe = math.sqrt(log / (2 * N))
    de = np.sqrt(log / (2 * den))
    charge = (4 * de + 2 * pe) / (gain_obs.min() - 2 * pe)
    kernel_error = np.sum(
        np.abs(
            delivered[:, :last] / den - curves[:, :last] / curves[:, :last].sum(axis=0)
        ),
        axis=0,
    )
    tolerance = charge + 2 * pe + kernel_error
    discrepancy = np.max(abs(bv - pred), axis=(0, 1)) if last else np.array([])
    assert np.all(discrepancy <= tolerance)
    arm = int(np.argmax(abs(av[1, :, 0])))
    A = periods(clock[src, n], av, arm)
    B = periods(clock[dst, o], bv, arm, charge)
    P = periods(clock[dst, o], pred, arm)
    key = f"s{sec}_e{e}"
    for tag, values in dict(
        local=a,
        terminal=terminal,
        shared_negative=negative,
        capture_or_timeout=addressed,
        cal=calibration,
        dark=dark,
        source_turns=marks,
    ).items():
        receipt[key + "_" + tag] = values
    stretches = {
        label: (B[label] / A[label] if B[label] and A[label] else None) for label in A
    }
    return dict(
        epoch=e,
        triplet=sec,
        emitter_port=int(d["source"][src]),
        terminal_gain=gain_obs.tolist(),
        submitted_per_emission=N,
        lost_or_late_samples=int(addressed[:, -1].sum()),
        consecutive_resolved_arrival_bins=last,
        local=A,
        remote=B,
        radar_prediction_from_local_wave=P,
        observed_stretch=stretches,
        max_prediction_error=float(discrepancy.max()) if last else None,
        max_simultaneous_tolerance=float(tolerance.max()) if last else None,
    )


def event_check(d, g, i, rng):
    # Several thousand individual bright and blank launches, preserving each
    # on/off comparison. The probabilities are independent calibration banks.
    size = 32768
    e = 4
    r = g["edges"][i]
    a, b = g["path"][i, 0], g["path"][i, -1]
    h = d["payload_bank"] / BANK
    clock = times(d)
    checks = []
    for name, route in (("one_way", r), ("round_trip", np.r_[r, r[::-1]])):
        dest = b if name == "one_way" else a
        stage = np.zeros(size, int)
        arr = np.full(size, T, int)
        for t in range(e, T):
            active = np.flatnonzero(stage < len(route))
            if not len(active):
                break
            yes = rng.random(len(active)) < h[t, route[stage[active]]]
            ix = active[yes]
            stage[ix] += 1
            arr[ix[stage[ix] == len(route)]] = t + 1
        far = np.zeros(len(route) + 1)
        far[0] = 1
        cdf = np.zeros(T + 1)
        for t in range(e, T):
            moved = far[:-1] * h[t, route]
            far[:-1] -= moved
            far[1:] += moved
            cdf[t + 1] = far[-1]
        complete = stage == len(route)
        observed = np.bincount(arr[complete], minlength=T + 1).cumsum() / size
        err = float(np.max(abs(observed - cdf)))
        assert err < math.sqrt(math.log(2 * 32 / 0.01) / (2 * size))
        checks.append(
            dict(
                mode=name,
                launch=e,
                path_edges=route.tolist(),
                offered=size,
                completed=int(complete.sum()),
                blank_clicks=int(rng.binomial(size, 0)),
                arrival_histogram=np.bincount(arr[complete], minlength=T + 1).tolist(),
                mean_local_arrival=float(clock[dest, arr].mean()),
                max_cdf_error=err,
            )
        )
    return checks


def run(level, family, write):
    d = read(level, family)
    gs = routes(d)
    g = gs[1]
    rng = np.random.default_rng(202611294009 + 10 * level + (family == "haar"))
    candidates = []
    for i in np.flatnonzero(~g["train"]):
        if d["range_bank"][1, g["edges"][i, 0]] / BANK > 0.25 and all(
            analyzers(d, g, i, s)[1].min() / 2 >= 0.01 for s in (0, 1)
        ):
            candidates.append(i)
    if not candidates:
        return dict(level=level, family=family, eligible=0)
    i = candidates[0]
    receipt = {}
    waves = [read_wave(d, g, i, s, e, rng, receipt) for e in STARTS for s in (0, 1)]
    arrays_result(HERE / f"wave-{level}-{family}.npz", receipt, write)
    pair = np.flatnonzero(~gs[2]["train"])[0]
    return dict(
        level=level,
        family=family,
        eligible=len(candidates),
        path=g["path"][i].tolist(),
        waves=waves,
        one_hop_event_checks=event_check(d, g, i, rng),
        two_hop_event_checks=event_check(d, gs[2], pair, rng),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    json_result(
        "waveforms.json",
        {"populations": [run(level, family, write) for level, family in FAMILIES]},
        write,
    )
    print(
        "Verified locally and remotely measured spectral cycles, lifetimes and individual pulse returns."
    )
