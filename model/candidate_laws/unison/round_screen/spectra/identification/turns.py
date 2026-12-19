"""Compare moving and standing interference phases at three measured signal ranges."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from ... import transit
from . import turn_replay

MANIFEST = "3ea643dcbb40bf526cce3caacde577bd2dfc81db2143f6afa6cbb384e16f0544"
HERE = Path(__file__).parent
PHI = 2*np.pi*np.arange(5)/5
BASIS = np.column_stack([np.cos(PHI), np.sin(PHI)])
FIT = 64
SLACK = 1.e-10


def records(folder=HERE):
    raw = (folder/"turns.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != MANIFEST:
        raise ValueError("unrecognized receipts")
    meta = json.loads(raw)
    seeds = [s for plans in turn_replay.PLAN.values() for s in plans.values()]
    if meta["collider"] != turn_replay.beacon_replay.KERNEL:
        raise ValueError("wrong kernel")
    traces = {}
    with np.load(folder/"turns.npz", allow_pickle=False) as data:
        if sorted(data.files) != sorted(map(str, seeds)):
            raise ValueError("changed trials")
        for seed, row in zip(seeds, meta["runs"], strict=True):
            values = data[str(seed)]
            length = min(turn_replay.SAMPLES, row["writes"])
            if (seed != row["seed"] or values.shape != (length, 3, 5)
                    or sha256(values.tobytes()).hexdigest() != row["recordings"]):
                raise ValueError("changed readings")
            traces[seed] = values
    return traces


def components(rates, indices):
    """Two signed local rates give a complex first harmonic under the ring hypothesis."""
    x, y = np.linalg.solve(BASIS[list(indices)], rates[:, list(indices)].T)
    return x+1j*y


def marker(z, lag):
    """The squared bearing survives zeros of the moving amplitude."""
    return z[lag:-lag]**2-z[:-2*lag]*z[2*lag:]


def fit(z):
    """Use only the training excerpt. Return a forecast for any elapsed count."""
    if len(z) < FIT:
        raise ValueError("insufficient active window")
    z = z[:FIT]
    lag = 4
    axis = marker(z, lag)
    if np.min(abs(axis)) <= .01*np.max(abs(z))**2:
        raise ValueError("unresolved axis")
    ticks = np.arange(FIT)
    omega, phase = np.polyfit(ticks[lag:-lag], np.unwrap(np.angle(axis))/2, 1)
    aligned = np.real(z*np.exp(-1j*(phase+omega*ticks)))

    def harmonic(t, angle):
        return np.column_stack([np.cos(angle*t), np.sin(angle*t)])

    def residual(angle):
        matrix = harmonic(ticks, angle)
        return np.linalg.norm(aligned-matrix @ np.linalg.lstsq(matrix, aligned, rcond=None)[0])

    grid = np.linspace(0., np.pi, 513)
    i = int(np.argmin([residual(x) for x in grid]))
    if i == 0 or i == len(grid)-1:
        raise ValueError("unresolved oscillation")
    angle = minimize_scalar(residual, bounds=(grid[i-1], grid[i+1]), method="bounded",
                            options=dict(xatol=1.e-12)).x
    coef = np.linalg.lstsq(harmonic(ticks, angle), aligned, rcond=None)[0]

    def forecast(t):
        return np.exp(1j*(omega*t+phase))*(harmonic(t, angle) @ coef)

    return float(omega), float(angle), forecast


def intersect(domain, lag, period, targets):
    """Intersect a frequency interval with periodic constraints. Keep the hull of aliases."""
    left, right = domain
    hits = []
    for lo, hi in targets:
        first = int(np.ceil((lag*left-hi-SLACK)/period))
        last = int(np.floor((lag*right-lo+SLACK)/period))
        for j in range(first, last+1):
            a = max(left, (lo+period*j-SLACK)/lag)
            b = min(right, (hi+period*j+SLACK)/lag)
            if a <= b:
                hits.append((a, b))
    if not hits:
        raise ValueError("no compatible frequency")
    return min(a for a, _ in hits), max(b for _, b in hits)


def enclose(z, error):
    """Necessary intervals for every rotating cosine within a per-sample complex error."""
    if error <= 0 or abs(z[0]) <= error:
        raise ValueError("unresolved first bearing")
    # Either sign of the clock gives the same axis modulo pi.
    turn = (-np.pi/2, np.pi/2)
    first = np.arcsin(error/abs(z[0]))
    for d, value in enumerate(z[1:], 1):
        if abs(value) <= error:
            continue
        angle = np.angle(value/z[0])
        radius = first+np.arcsin(error/abs(value))
        turn = intersect(turn, d, np.pi, [(angle-radius, angle+radius)])

    mid = sum(turn)/2
    width = (turn[1]-turn[0])/2
    clock = (0., np.pi)
    for lag in range(1, (len(z)+1)//2):
        j = lag+np.argmax(abs(z[lag:-lag]))
        if abs(z[j]) <= error:
            continue
        left, right = z[j-lag], z[j+lag]
        phase = np.exp(1j*mid*lag)
        ratio = np.real((phase*left+phase.conjugate()*right)/(2*z[j]))
        bound = (2*error+lag*width*(abs(left)+abs(right))/2)/abs(z[j])
        lo, hi = max(-1., ratio-bound-SLACK), min(1., ratio+bound+SLACK)
        if lo > hi:
            raise ValueError("inconsistent time recurrence")
        a, b = np.arccos(hi), np.arccos(lo)
        clock = intersect(clock, lag, 2*np.pi, [(a, b), (-b, -a)])
    return dict(turn=list(map(float, turn)), clock=list(map(float, clock)))


def compare(rates):
    z = components(rates, (0, 1))
    other = components(rates, (2, 3))
    turn, clock, prediction = fit(z)
    ticks = np.arange(len(z))
    wave = prediction(ticks)
    expected = np.real(wave[:, None]*np.exp(-1j*PHI))
    held = rates[FIT:]
    relative = np.linalg.norm(held-expected[FIT:])/np.linalg.norm(held)
    # A resting axis has only one spatial profile even with a free amplitude per time.
    s = np.linalg.svd(held, compute_uv=False)
    stationary = np.linalg.norm(s[1:])/np.linalg.norm(s)
    first = np.max(abs(z-wave))/np.max(abs(z))
    second = np.max(abs(other-wave))/np.max(abs(other))
    if max(first, second) > .01:
        raise ValueError("witness outside the comparison class")
    return dict(turn=turn, clock=clock, span=len(z)-1, held=float(relative),
                stationary=float(stationary), worst=float(max(first, second)),
                forward=enclose(z, .01*np.max(abs(z))),
                separate=enclose(other, .01*np.max(abs(other))))


def delays(trace, separation):
    """Bracket the adjacent marker time by one active interval around the dated crest."""
    ages = []
    for i in (separation, -separation):
        for threshold in (256, 512, 1024):
            hit = transit.mark(trace[:, i], threshold)
            if hit is None:
                raise ValueError("no completed front")
            ages.append(hit[0]-.5+hit[1])
    return [float(min(ages)-1), float(max(ages)+1)]


def union(row, field):
    left = row["forward"][field]
    right = row["separate"][field]
    return min(left[0], right[0]), max(left[1], right[1])


def dilation(ring, moving, separation, max_delay):
    """Outer bounds for a possibly common conversion from a standing clock."""
    front = ring["delays"][separation-1]
    angle = PHI[separation]
    turn = union(ring[moving], "turn")
    slow = 0. if turn[0]*turn[1] <= 0 else min(map(abs, turn))
    fast = max(map(abs, turn))
    low = slow*max(0., front[0]-max_delay)/angle
    high = fast*front[1]/(2*np.sin(angle/2))
    static = max(map(abs, union(ring["stand"], "turn")))*front[1]/(2*np.sin(angle/2))
    if not (0 <= low <= high < 1 and static < 1):
        raise ValueError("unresolved subluminal interval")
    a, b = union(ring[moving], "clock")
    c, d = union(ring["stand"], "clock")
    return dict(beta=[float(low), float(high)], static_limit=float(static), ratio=[a/d, b/c],
                conversion=[float(a/d*np.sqrt((1-static**2)/(1-low**2))), float(b/c/np.sqrt(1-high**2))])


def latency(near, far, moving, separation):
    """Minimum excess delay on the outer ring required by a common phase conversion."""
    upper = near[moving]["tests"][separation-1]["conversion"][1]
    test = far[moving]["tests"][separation-1]
    lower = test["ratio"][0]*np.sqrt(1-test["static_limit"]**2)
    if lower > upper:
        raise ValueError("no possible relative speed")
    turn = union(far[moving], "turn")
    if turn[0]*turn[1] <= 0:
        raise ValueError("unresolved circulation")
    max_flight = PHI[separation]*np.sqrt(1-(lower/upper)**2)/min(map(abs, turn))
    return float(far["delays"][separation-1][0]-max_flight-near["delays"][separation-1][1])


def wave_control(observations):
    """Predict all fifteen stations from the calibration and drive settings alone."""
    from . import impulse, single

    log, tape, receipts = turn_replay.receive.both(1804)
    manifest = json.loads((HERE/"turns.json").read_bytes())
    if receipts != manifest["calibration"]:
        raise ValueError("unrecognized calibration")
    faces = log["faces"]
    response = single.fit(faces, tape["rate"])[0]
    values, modes = single.spectrum(response)
    stations = turn_replay.sites(faces)
    if list(stations.values()) != list(manifest["rings"].values()):
        raise ValueError("changed station order")
    hashes = {x["seed"]: x["pulses"] for x in manifest["runs"]}
    results = {}
    for i, (step, plan) in enumerate(turn_replay.PLAN.items()):
        for kind, seed in plan.items():
            drives = turn_replay.drives(values, modes, stations[step], kind)
            if sha256(json.dumps(drives).encode()).hexdigest() != hashes[seed]:
                raise ValueError("drive changed")
            if kind == "front":
                continue
            inputs = np.zeros((len(values), 2))
            for opening, corner, value in drives:
                inputs[corner, opening-1] = value
            observed = observations[seed][1:]
            replies = impulse.propagate(response, inputs, len(observed)+1)
            prediction = (replies[1:, :, 0]+replies[:-1, :, 1])[:, list(stations.values())]
            off = np.arange(3) != i
            diff = (prediction-observed)[:, off]
            results[str(seed)] = float(np.linalg.norm(diff)/np.linalg.norm(observed[:, off]))
    return results


def measure():
    observations = records()
    rings = []
    for i, (step, plan) in enumerate(turn_replay.PLAN.items()):
        ring = dict(step=step)
        for setting, seed in plan.items():
            samples = observations[seed][:, i]
            if setting == "front":
                ring["delays"] = [delays(samples, k) for k in (1, 2)]
            else:
                ring[setting] = compare(samples[1:])
        rings.append(ring)
    for ring in rings:
        for moving in ("forward", "back"):
            ring[moving]["tests"] = [
                dilation(ring, moving, k, min(r["delays"][k-1][1] for r in rings))
                for k in (1, 2)]
    extra = {direction: [latency(rings[0], rings[-1], direction, k) for k in (1, 2)]
             for direction in ("forward", "back")}
    return dict(law="Unison Arc", inputs=MANIFEST, rings=rings, excess_delay=extra,
                outside=wave_control(observations))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n", encoding="utf-8")
