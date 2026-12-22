"""Compare separately clocked probe recoil with the booked gateway cyclic band."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from math import asin, atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...clock_readout import signed_error
from ..gateway_cyclic_clock import measure as ring

HERE = Path(__file__).resolve().parent
OPTICAL = ring.optical
SEEDS = (230591, 230597)
CALIBRATION_SEEDS = (230603, 230609)
FAMILY = 2**19
SHOTS = 2**31
N = ring.N
BINS = np.arange(-(N//2), N//2+1)
SITES = np.arange(N)
ATTEMPTS = 16
PERIODS = 160
ETA = pi/(2*PERIODS)
SURVIVAL = (1-2.**-ATTEMPTS)**(2*N*PERIODS)
TOL = 5e-11
RUNG = (0, 2)
ARM = np.array([[0., 1.], [1., 0.]])
MATERIAL_METER = np.exp(-2j*pi*np.outer(BINS, SITES)/N)/sqrt(N)
PROBE_METER = np.exp(-2j*pi*np.outer(SITES, BINS)/N).T/sqrt(N)
OFFERS = tuple(range(-2600, 2601, 25))
SHIFTS = (1, -1, 2, -2)
LOSSES = 4
SUMMARY_JOINT = ("gateway_loss", "axial_refusal", "opposite_line_refusal", "timeout")


def mass(wave):
    return np.sum(abs(wave)**2, axis=tuple(range(1, wave.ndim)))


def norm(wave):
    return float(np.vdot(wave, wave).real)


def cyclic(k):
    return np.exp(2j*pi*k*SITES/N)/sqrt(N)


@cache
def period_matrix(gap, k, parked):
    spatial = cyclic(k)
    basis = np.eye(2)[:, None, None, :] * spatial[None, None, :, None]
    basis = np.broadcast_to(basis, (2, 3, N, 2))
    moved = ring.period(basis, gap, parked)
    matrix = np.einsum("n,irnb->rbi", spatial.conj(), moved)
    exact = np.einsum("n,rbi->irnb", spatial, matrix)
    np.testing.assert_allclose(moved, exact, atol=TOL, rtol=0)
    adjoint = matrix.conj().swapaxes(-1, -2)
    _, frames = np.linalg.eigh((matrix-adjoint)*.5j)
    lines = -np.angle(np.sum(frames.conj()*(matrix @ frames), axis=1))
    np.testing.assert_allclose(matrix @ frames, frames*np.exp(-1j*lines)[:, None, :], atol=TOL, rtol=0)
    return matrix, frames, lines


def herald(rails, gap, line):
    _, basis, _ = period_matrix(gap, 0, False)
    ray = basis[np.asarray(RUNG), :, line]
    circular = rails[:, RUNG]
    payloads = np.einsum("rb,hrb->hr", ray.conj(), circular)[..., None]*ray
    refusal = np.column_stack((mass(rails[:, 1]), mass(circular)-mass(payloads)))
    np.testing.assert_allclose(mass(payloads)+refusal.sum(axis=1), mass(rails), atol=TOL, rtol=0)
    return payloads, refusal


def probe_frequencies(setting):
    return (3+setting/1000)/2, (3-setting/1000)/2


@cache
def scattering(gap, k, setting, parked, disconnected):
    incoming, frame_in, _ = period_matrix(gap, 0, parked)
    outgoing, frame_out, _ = period_matrix(gap, k, parked)
    w_in, w_out = probe_frequencies(setting)
    free = np.zeros((3, 4, 4), complex)
    free[:, :2, :2] = np.exp(-1j*w_in)*incoming
    free[:, 2:, 2:] = np.exp(-1j*w_out)*outgoing
    angle = 0. if disconnected else ETA
    pulse = np.kron(np.cos(angle)*np.eye(2)-1j*np.sin(angle)*ARM, np.eye(2))
    evolved = np.linalg.matrix_power(pulse @ free, PERIODS)[:, :, :2]
    np.testing.assert_allclose(evolved.conj().swapaxes(-1,-2) @ evolved,
                               np.broadcast_to(np.eye(2), (3, 2, 2)), atol=TOL, rtol=0)
    frames = (frame_in, frame_out)
    return evolved.reshape(3, 2, 2, 2)[np.asarray(RUNG)], tuple(f[np.asarray(RUNG)] for f in frames)


def outputs(payloads, gap, k, setting, parked=False, disconnected=False):
    evolution, frames = scattering(gap, k, setting, parked, disconnected)
    wave = np.einsum("rabi,hri->hrab", evolution, payloads)
    projected = np.stack([np.einsum("hrb,rbl->hrl", wave[:, :, arm], frame.conj())
                          for arm, frame in enumerate(frames)], axis=-2)
    np.testing.assert_allclose(mass(projected), mass(payloads), atol=TOL, rtol=0)
    return projected, frames


def count(rng, table):
    weights = np.maximum(table, 0.)
    weights[weights < 1e-23] = 0.
    assert abs(weights.sum()-1.) < TOL
    return rng.multinomial(SHOTS, (weights/weights.sum()).ravel()).reshape(table.shape)


def losses(earlier, heralded, refused):
    return np.column_stack((earlier, refused, (1-SURVIVAL)*mass(heralded)))


def select(rng, base, payloads, gap, k, line, parked):
    scans = []
    winner = None
    for offered in (OFFERS, None):
        if offered is None:
            offered = range(max(-2600, winner-35), min(2600, winner+35)+1)
        choices = []
        for setting in offered:
            out, _ = outputs(payloads, gap, k, setting, parked)
            counts = count(rng, np.r_[base.sum(axis=0), SURVIVAL*np.sum(abs(out)**2, axis=(0, 1)).ravel()])
            hit = int(counts[LOSSES+2+line])
            seen = int(counts[LOSSES:].sum())
            choices.append((hit/seen, -setting))
            scans.append([setting, *counts.tolist()])
        _, number = max(choices)
        winner = -number
    return winner, scans


def signed_clock(rng, admitted, phasor):
    result = []
    readings, radii = [], []
    for axis, part in (("X", phasor.real), ("Y", phasor.imag)):
        raw = count(rng, np.array([1-admitted, admitted*(1+part)/2, admitted*(1-part)/2]))
        sampled = int(raw[1:].sum())
        result.append({"axis": axis, "counts": raw.tolist()})
        readings.append((int(raw[1])-int(raw[2]))/sampled)
        radii.append(signed_error(sampled, FAMILY))
    x, y = readings
    centre = atan2(y, x)
    radius = asin(hypot(*radii)/hypot(x, y))
    return centre, radius, result


def phase_pair(rng, active, phasors):
    base, err, first = signed_clock(rng, active[0], phasors[0])
    step, width, second = signed_clock(rng, active[1], phasors[1])
    assert 2*err+width < pi
    winding = round((2*base-step)/(2*pi))
    held = (step+2*pi*winding)/2
    lo, hi = max(base-err, held-width/2), min(base+err, held+width/2)
    assert lo <= hi
    return [lo, hi], [first, second]


def material_clock(rng, waves, gap, k, parked):
    matrix = period_matrix(gap, k, parked)[0][np.asarray(RUNG)]
    evolved = waves
    admission = norm(waves)
    phases = []
    for _ in range(2):
        evolved = np.einsum("rij,hrj->hri", matrix, evolved)
        phases.append(np.vdot(evolved, waves)/admission)
    at_stop = [admission*(1-2.**-ATTEMPTS)**(2*N*t) for t in (1, 2)]
    return phase_pair(rng, at_stop, phases)


def pair_meters(k):
    wave = np.outer(cyclic(0), cyclic(0))
    relative = np.exp(2j*pi*k*(SITES[:, None]-SITES[None, :])/N)
    jointly = [MATERIAL_METER @ state @ PROBE_METER.T for state in (wave, wave*relative)]
    rates = abs(np.array(jointly))**2
    origin = N//2
    ideal = np.zeros_like(rates)
    ideal[0, origin, origin] = 1.
    ideal[1, origin+k, origin-k] = 1.
    np.testing.assert_allclose(rates, ideal, atol=TOL, rtol=0)
    return rates


def standards(rng):
    readings = {}
    for name, meter in (("marked", MATERIAL_METER), ("probe", PROBE_METER)):
        rows = []
        for k in BINS:
            # Prepare independently of the two readout matrices.
            angles = 2*pi*k*SITES/N
            reference = (np.cos(angles) + 1j*np.sin(angles))/sqrt(N)
            taps = count(rng, abs(meter @ reference)**2)
            assert taps[k+N//2] == SHOTS
            rows.append(taps.tolist())
        readings[name] = rows
    for angle in (-.5, .5):
        interval, raw = phase_pair(rng, [1., 1.], [np.exp(1j*angle*t) for t in (1, 2)])
        assert interval[0] <= angle <= interval[1]
        readings[f"clock_{angle}"] = raw
    return readings


def moving_read(rng, base, payloads, gap, k, line, setting, parked=False):
    modes, frames = outputs(payloads, gap, k, setting, parked)
    rates = pair_meters(k)
    joint = np.einsum("hral,axy->hralxy", abs(modes)**2, rates)
    detected = count(rng, np.column_stack((base, SURVIVAL*joint.reshape(len(base), -1))))
    observed = detected[:, LOSSES:].reshape(len(base), len(RUNG), 2, 2, N, N)
    occupied = observed.sum(axis=(0, 1, 3)) > 0
    assert not np.any(occupied & (rates <= .5))
    assert occupied[1, N//2+k, N//2-k]
    assert all(BINS[a]+BINS[b] == 0 for _, a, b in np.argwhere(occupied))
    hit = int(observed[:, :, 1, line].sum())
    exposed = int(observed.sum())
    brightness = hit/exposed - signed_error(exposed, FAMILY)/2
    assert brightness > .35
    detuning = 2*asin(2*sin(ETA/2)/sqrt(brightness))
    w_in, w_out = probe_frequencies(setting)
    incident, before = material_clock(rng, payloads, gap, 0, parked)
    reflected = modes[:, :, 1, line, None]*frames[1][None, :, :, line]*sqrt(SURVIVAL)
    outgoing, after = material_clock(rng, reflected, gap, k, parked)
    probe_in, probe_before = phase_pair(rng, [norm(payloads)]*2, [np.exp(1j*w_in*t) for t in (1, 2)])
    probe_out, probe_after = phase_pair(rng, [norm(reflected)]*2, [np.exp(1j*w_out*t) for t in (1, 2)])
    gain = [outgoing[0]-incident[1], outgoing[1]-incident[0]]
    loss = [probe_in[0]-probe_out[1], probe_in[1]-probe_out[0]]
    sign = 2*line-1
    for material in (incident, outgoing):
        low, high = sorted(sign*value for value in material)
        assert 0 < low <= high < pi
    assert max(abs(value) for value in loss) < pi-detuning
    assert max(abs(emitted-absorbed) for emitted in loss for absorbed in gain) < 2*pi-detuning
    assert max(gain[0], loss[0]-detuning) <= min(gain[1], loss[1]+detuning)

    q_wave = cyclic(k)
    q_phasor = np.vdot(q_wave, np.roll(q_wave, -1))
    q, qr, spatial = signed_clock(rng, norm(reflected), q_phasor)
    assert abs(q-2*pi*k/N) <= qr+TOL

    inference = None
    signed_delta = sorted(sign*x for x in (loss[0]-detuning, loss[1]+detuning))
    if not parked:
        assert signed_delta[0] > 0 and signed_delta[1] < pi
        angles = (max(0., abs(q)-qr), min(pi, abs(q)+qr))
        inversion = [atan2(cos(delta)-cos(angle), sin(delta))
                     for delta, angle in zip(signed_delta[::-1], angles, strict=True)]
        standing = sorted(sign*x for x in incident)
        assert max(standing[0], inversion[0]) <= min(standing[1], inversion[1])
        assert max(abs(emitted-absorbed) for emitted in loss for absorbed in gain) <= detuning
        inference = inversion
    else:
        assert loss[0]-detuning <= 0 <= loss[1]+detuning
        assert gain[0] <= 0 <= gain[1]

    cut, _ = outputs(payloads, gap, k, setting, parked, disconnected=True)
    assert norm(cut[:, :, 1]) < TOL
    cut_tape = count(rng, np.column_stack((base, SURVIVAL*np.sum(abs(cut)**2, axis=1).reshape(len(base), -1))))
    assert not np.any(cut_tape[:, LOSSES+2:])
    uses = np.flatnonzero(detected)
    return {"joint": np.column_stack((uses, detected.ravel()[uses])).tolist(),
            "cut": cut_tape.tolist(), "brightness_lower_99": brightness,
            "detuning_radius": detuning, "material_gain": gain, "probe_loss": loss,
            "material_clock_intervals": [incident, outgoing], "probe_clock_intervals": [probe_in, probe_out],
            "held_standing_inversion": inference, "cyclic_phase": [q, qr],
            "readouts": {"material": [before, after], "probe": [probe_before, probe_after], "cyclic": spatial}}


def run():
    sources = OPTICAL.open_sources()
    earlier = (ring.HERE/"records.json.gz").read_bytes()
    preceding = json.loads(gzip.decompress(earlier))
    for key in ("formation_excerpt_sha256", "gateway_sources_sha256", "earlier_exit_sha256"):
        assert preceding[key] == sources[key]
    checked = {tuple(rec["source"]): rec for rec in preceding["donors"]}
    out = []
    labs = [np.random.default_rng(s) for s in SEEDS]
    calibration = [standards(np.random.default_rng(s)) for s in CALIBRATION_SEEDS]
    route_data = json.loads(gzip.decompress((OPTICAL.gateway.HERE/"gateway_sources.json.gz").read_bytes()))
    routes = {tuple(r["source"]): r for r in route_data["routes"]}
    for source in sources["donors"]:
        route = routes[source["source"]]
        gate = route["gates"][route["selected_slot"]]
        peer = route["peer_excerpt"]
        left = gate["peer_port"]
        right = OPTICAL.exit_fringe.choose_exit(gate, peer)[1]
        cycle = ring.find_cycle(left, right)
        assert tuple(checked[source["source"]]["cycle"]) == cycle
        clear = OPTICAL.gateway.material(peer, right, 0)
        axis = np.eye(3)[np.argmin(abs(clear))]
        other = axis - (clear @ axis)*clear
        ring.verify_contacts(cycle, clear, other/np.linalg.norm(other))
        data = {"source": source["source"], "cycle": cycle, "history": source["history"], "stations": []}
        gap = source["gap"]
        for rng in labs:
            runs = []
            for original, earlier_losses in zip(source["launches"], source["misses"], strict=True):
                rails = original @ clear.conj()
                np.testing.assert_allclose(original, rails[..., None]*clear, atol=TOL, rtol=0)
                measured = {}
                for line in (1, 0):
                    payloads, refusals = herald(rails, gap, line)
                    base = losses(earlier_losses, payloads, refusals)
                    settings = [(k, False) for k in SHIFTS]
                    if line == 1:
                        settings.append((1, True))
                    for k, park in settings:
                        winner, scan = select(rng, base, payloads, gap, k, line, park)
                        result = moving_read(rng, base, payloads, gap, k, line, winner, park)
                        measured[f"{line}/{k}/{int(park)}"] = {"winner": winner, "scan": scan, **result}
                runs.append(measured)
            data["stations"].append(runs)
        out.append(data)
    assert len(out)*len(labs)*2*9*(len(OFFERS)+71+150) < FAMILY
    return {**{key: value for key, value in sources.items() if key != "donors"},
            "cyclic_clock_receipt_sha256": sha256(earlier).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "seeds": SEEDS, "calibration_seeds": CALIBRATION_SEEDS, "meter_calibrations": calibration,
            "original_starts": SHOTS, "periods": PERIODS,
            "attempts_per_booking": ATTEMPTS, "loss_labels": SUMMARY_JOINT, "bins": BINS.tolist(),
            "joint_axes": ["gateway_history", "circular_rung", "probe_arm", "material_line", "k_material", "k_probe"],
            "donors": out}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = OPTICAL.gateway.held.encoded(result)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Cyclic recoil receipt differs")
    rows = [r for donor in result["donors"] for station in donor["stations"]
            for launch in station for r in launch.values()]
    print(json.dumps({"settings": len(rows), "min_bright_lower": min(row["brightness_lower_99"] for row in rows),
                      "max_detuning": max(row["detuning_radius"] for row in rows)}, indent=2))


if __name__ == "__main__":
    main()
