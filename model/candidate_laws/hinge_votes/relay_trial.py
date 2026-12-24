"""Two clock transfers date a disturbed receiver. A third path predicts its hidden lane."""

from random import Random
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.agreement import switched
from . import centroid, kernel, prepare, rays, ray_trial, relay, trial


def routes(s, arms, side, sources):
    """Controller only. Choose three disjoint paths that meet only at the receiver."""
    h = len(arms[0]) - 1
    clocks = [r for i, r in enumerate(arms) if i != side]
    used = set(sum(clocks, []))
    candidates = [arms[side][:2]]
    for _ in range(h):
        candidates = [
            r + [int(j)]
            for r in candidates
            for j in s.across[r[-1]]
            if j not in used and j not in r and j not in sources
        ]
    for src, d in zip(sources, (h + 2, h + 4), strict=True):
        depth = ray_trial.depths(s, src)
        candidates = [r for r in candidates if depth[r[-1]] >= d + h - 1]
    [third] = candidates
    return [r[::-1] for r in clocks + [third]]


def observation(s, plans, data, bound, rng):
    predictions = []
    for route in plans:
        books = {i: rays.detector(data[:, i], bound, relay.BITS) for i in route[:-1]}
        initial = trial.grid(data[:2, route[0]], bound)
        predictions.append(relay.predict(s, route, books, initial, rng))
    return predictions


def central(s, plans, data, bound):
    centre = plans[0][-1]
    lanes = [relay.lane(s, centre, r[-2]) for r in plans]
    if set(lanes) != {0, 1, 2}:
        raise ValueError("Overlapping receivers")
    raw = rays.detector(data[:, centre], bound, relay.BITS)
    return raw[:, :, lanes]


def quiet(s, plans, data, bound, rng):
    predictions = observation(s, plans, data, bound, rng)
    raw = central(s, plans, data, bound)
    initial = trial.grid(data[:2, plans[0][-1]], bound)
    order = [relay.lane(s, plans[0][-1], r[-2]) for r in plans]
    clock = initial[:, :, order]
    ticks = relay.phase_clock(raw, clock, 0)
    if len(ticks) != len(raw):
        raise ValueError("Quiet centre failed calibration")
    transfers = []
    for j, p in enumerate(predictions):
        perm = list(range(len(raw)))
        rng.shuffle(perm)
        transfers.append(relay.calibrate(p, raw[perm, :, j], [ticks[t] for t in perm]))
    return transfers, rays.meter(clock)


def blind(messages, visible):
    a = relay.identify(messages[0], visible[:, :, 0])
    b = relay.identify(messages[1], visible[:, :, 1])
    labelled = relay.agreed(a, b)
    return {t: (i, messages[2][t]) for t, i in labelled.items() if t in messages[2]}


def departure(predicted, visible, clock):
    """First unambiguous change in the common window, before opening the third lane."""
    for position in sorted(predicted):
        if position.denominator != 1 or not 1 <= position <= len(clock):
            raise ValueError("Invalid transferred position")
        index, guess = predicted[position]
        residual = abs(
            np.column_stack([visible[index], guess]) - clock[int(position) - 1]
        )
        if np.any(residual > np.array([relay.EPS, relay.EPS, relay.LIMIT])):
            return int(position)
    raise ValueError("No visible change")


def challenge(s, plans, data, bound, control, d, h, rng):
    transfers, clock = control
    forecasts = observation(s, plans, data, bound, rng)
    messages = [relay.apply(p, c) for p, c in zip(forecasts, transfers, strict=True)]
    raw = central(s, plans, data, bound)
    perm = list(range(len(raw)))
    rng.shuffle(perm)
    records = raw[perm]
    visible = records[:, :, :2].copy()
    predicted = blind(messages, visible)
    onset = departure(predicted, visible, clock)
    selected = list(range(onset, onset + 2 * h))
    if not set(selected).issubset(predicted):
        raise ValueError(("Missing comparison", selected, sorted(map(str, predicted))))
    # Predict both finite moments before exposing the third lane.
    baseline = clock[onset - 1 : onset + 2 * h - 1]
    estimated = []
    for t in selected:
        index, guess = predicted[t]
        estimated.append(np.column_stack([visible[index], guess]))
        # Audit causal custody separately. Removing all later reports,
        # including any feedback of this hidden word, must leave it fixed.
        [prefix] = observation(s, plans[2:], data[: t - 1], bound, rng)
        if np.any(relay.apply(prefix, transfers[2])[t] != guess):
            raise ValueError("Prediction changed on removing future replies")
    signal = np.stack(estimated) - baseline
    forecasts = [
        centroid.pair(signal[:n], (relay.EPS, relay.EPS, relay.LIMIT))
        for n in range(4, 2 * h + 1, 4)
    ]
    # Only now open the hidden lane and the original ordering.
    if onset != d:
        raise ValueError("Unannounced onset missed")
    rows = []
    for t in selected:
        index, guess = predicted[t]
        if perm[index] != t - 1 or max(abs(records[index, :, 2] - guess)) > relay.LIMIT:
            raise ValueError("Hidden lane or assignment missed")
        rows.append(records[index])
    rows = np.stack(rows)
    moments = [
        centroid.pair((rows - baseline)[:n], (relay.EPS,) * 3)
        for n in range(4, 2 * h + 1, 4)
    ]
    for prediction, measured in zip(forecasts, moments, strict=True):
        for (lo, hi), (a, b) in zip(prediction, measured, strict=True):
            if a < lo or b > hi:
                raise ValueError("Withheld moment outside forecast")
    if np.any(np.max(abs(rows - baseline), axis=(1, 2)) <= relay.EPS):
        raise ValueError("Missing signal in the window")
    local = []
    for t, row in zip(selected, rows, strict=True):
        tags = frozenset.union(*rays.options(clock, row, relay.EPS))
        local.append(sorted(tags))
    # Swap the final two timed attachments on one lane only.
    i, j = (predicted[t][0] for t in selected[-2:])
    damaged = visible.copy()
    damaged[[i, j], :, 0] = damaged[[j, i], :, 0]
    try:
        blind(messages, damaged)
    except ValueError as exc:
        if str(exc) != "Clock witnesses disagree":
            raise
    else:
        raise ValueError("Late swap accepted")
    # Keep one sign rather than the three words.
    for k in (0, 1):
        coarse = {t: np.sign(messages[k][t][:1]) for t in selected}
        try:
            relay.identify(coarse, np.sign(visible[:, :1, k]))
        except ValueError as exc:
            if str(exc) != "Ambiguous packet":
                raise
        else:
            raise ValueError("One sign identified every event")
    return dict(local=local, assigned=selected, forecast=forecasts, measured=moments)


def experiment(level):
    centre, radius, h = {3: (63, 10, 2), 4: (192, 16, 4)}[level]
    s = Screen(level)
    seed = 14130412 + level
    rng = Random(seed)
    n = 3 * h + 3
    chart, arms, _ = ray_trial.layout(s, centre, radius, 0, h)
    address = {(x, y): int(i) for i, (x, y, side, _, _) in chart.items() if not side}
    pilot, pilot_sha, _ = kernel.release(s, law.opening(s, seed), 1, bits=112)
    _, op = prepare.prepare_disk(s, pilot[0], centre, radius, 0, 1)
    base, base_sha, bound = kernel.release(s, op, n, bits=112)
    cases = []
    for side, (x, y) in enumerate(ray_trial.BEARINGS):
        sources = [address[x * d // 2, y * d // 2] for d in (h + 2, h + 4)]
        plans = routes(s, arms, side, sources)
        control = quiet(s, plans, base, bound, rng)
        results = []
        for src, d in zip(sources, (h + 2, h + 4), strict=True):
            data, trace, error = kernel.release(s, switched(s, op, [src]), n, bits=112)
            ray_trial.check_switch(s, src, base[0], data[0])
            outcome = challenge(s, plans, data, error, control, d, h, rng)
            results.append(dict(source=src, sha256=trace, **outcome))
        shifts = [
            centroid.cross(x, y)
            for x, y in zip(*(item["measured"] for item in results), strict=True)
        ]
        cases.append(
            dict(
                paths=plans,
                shifts=shifts,
                calibration=[[str(r), str(b), held] for r, b, held in control[0]],
                results=results,
            )
        )
    return dict(
        level=level,
        seed=seed,
        centre=centre,
        pilot=pilot_sha,
        quiet=base_sha,
        error=str(bound),
        arms=cases,
    )


def survey():
    return [experiment(level) for level in (3, 4)]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
