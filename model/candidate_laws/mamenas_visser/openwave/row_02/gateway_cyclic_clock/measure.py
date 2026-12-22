"""Read a repeated cyclic phase shell on the intact gateway marked packet."""

import argparse
import gzip
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...clock_readout import signed_error
from ..gateway_dual_return import measure as returned
from ..gateway_native_parity import measure as parity
from ..gateway_optical import source as optical

HERE = Path(__file__).resolve().parent
EXIT = optical.exit_fringe
GATEWAY = optical.gateway
N = 5
ATTEMPTS = 6
VISIT = 1 - 2.**-ATTEMPTS
SHOTS = 2**27
FAMILY = 2**18
SEEDS = (229151, 229157)
RUNGS = np.arange(-1, 2)
WINDINGS = (0, 1, -1, 2, -2)
TOL = 2e-12


def find_cycle(left, right):
    edges = set(GATEWAY.recoil.law.LABELLING)
    links = {u: sorted(v for v in range(12) if tuple(sorted((u, v))) in edges) for u in range(12)}

    def extend(path):
        if len(path) == 2*N:
            return path if left in links[path[-1]] else None
        for peer in links[path[-1]]:
            if peer not in path:
                result = extend((*path, peer))
                if result is not None:
                    return result
        return None

    path = extend((left, right))
    assert path is not None
    return path


def layers(park):
    first = tuple((2*j, 2*j+1) for j in range(N))
    second = tuple((2*j+1, (2*j+2)%(2*N)) for j in range(N))
    return first, first if park else second


def membership(ray):
    return np.diag([0., 0., 0., 1., 1., 1.]) + np.outer(ray, ray.conj())


def verify_contacts(cycle, clear, other):
    """Check all vacuum and one-mark basis vectors against the complete two-port maps."""
    u, v = np.r_[clear, np.zeros(3)], np.r_[other, np.zeros(3)]
    for start, finish in ((u, v), (v, u)):
        basis = [np.outer(start, finish)]
        for ray in np.eye(6)[3:]:
            basis.extend([np.outer(ray, finish), np.outer(start, ray)])
        left, right = membership(finish), membership(start)
        for layer in layers(False):
            for a, b in layer:
                edge = tuple(sorted((cycle[a], cycle[b])))
                for index, sign in enumerate(("+", "-")):
                    turn = optical.continuation.full_turn(edge, sign)
                    reference = np.zeros((6, 6))
                    reference[:3, :3], reference[3:, 3:] = returned.calibrated_turns(edge, sign)
                    s = 1 - 2*index
                    for wave in basis:
                        post = turn @ ((wave+s*wave.T)/2) @ turn.T
                        corrected = reference.T @ post @ reference
                        admitted = left @ corrected @ right.T
                        np.testing.assert_allclose(admitted, s*wave.T/2, atol=TOL, rtol=0)
                        np.testing.assert_allclose(corrected-admitted, wave/2, atol=TOL, rtol=0)


def translation(wave, park=False):
    carried = wave.copy().reshape(*wave.shape[:-2], 2*N)
    for layer in layers(park):
        for a, b in layer:
            carried[..., [a, b]] = carried[..., [b, a]]
    return carried.reshape(wave.shape)


def coin(wave, g):
    angle = RUNGS[:, None, None]*g/2
    return np.cos(angle)*wave - 1j*np.sin(angle)*wave[..., ::-1]


def verify_coin(clear, other, modes, gap):
    u, v = np.r_[clear, np.zeros(3)], np.r_[other, np.zeros(3)]
    vacuum = np.kron(u, v)
    pairs = [(np.kron(np.r_[np.zeros(3), rung], v), np.kron(u, np.r_[np.zeros(3), rung]))
             for rung in modes.T]
    operator = np.zeros((36, 36), complex)
    for number, (left, right) in zip(RUNGS, pairs, strict=True):
        operator += number*(np.outer(left, right.conj()) + np.outer(right, left.conj()))
    pulse = expm(-1j*gap/2*operator)
    np.testing.assert_allclose(pulse @ vacuum, vacuum, atol=TOL, rtol=0)
    for number, (left, right) in zip(RUNGS, pairs, strict=True):
        angle = number*gap/2
        np.testing.assert_allclose(pulse @ left, np.cos(angle)*left-1j*np.sin(angle)*right, atol=TOL, rtol=0)
        np.testing.assert_allclose(pulse @ right, np.cos(angle)*right-1j*np.sin(angle)*left, atol=TOL, rtol=0)


def period(wave, g, park):
    return coin(translation(coin(wave, g), park), g)


def contrast(left, right):
    return np.sum(left.conj()*right, axis=(-1, -2))


def count(rng, law):
    positive = np.maximum(law, 0.)
    positive[positive < 1e-22] = 0.
    assert abs(positive.sum()-1.) < TOL
    return rng.multinomial(SHOTS, (positive/positive.sum()).ravel()).reshape(law.shape)


def banks(rng, before, after, missed, slots, copy=False):
    mass = contrast(before, before).real
    np.testing.assert_allclose(contrast(after, after), mass, atol=TOL, rtol=0)
    survived = VISIT**slots
    earlier = missed[:, None]
    stops = (1-VISIT)*(VISIT**np.arange(slots))[None, :]*mass.sum(axis=1)[:, None]
    shape = contrast(after, np.roll(after, -1, axis=-2))

    def acquire(value):
        signed = np.stack((mass+value, mass-value), axis=-1).reshape(len(mass), -1)/2
        return count(rng, np.concatenate((earlier, stops, survived*signed), axis=1))

    late = np.stack((contrast(before+after, before+after).real,
                     contrast(before-after, before-after).real), axis=-1)/4
    if copy:
        late = np.repeat(mass[..., None]/2, 2, axis=-1)
    clock = count(rng, np.concatenate((earlier, stops, survived*late.reshape(len(mass), -1)), axis=1))
    return {"clock_X": clock, "space_X": acquire(shape.real), "space_Y": acquire(shape.imag)}


def decode(tape, slots):
    counted = tape[:, slots+1:].sum(axis=0).reshape(3, 2)
    numbers = counted.sum(axis=1)
    assert np.all(numbers > 0)
    records = (counted[:, 0]-counted[:, 1])/numbers
    bounds = np.array([signed_error(int(n), FAMILY) for n in numbers])
    return records, bounds


def forecast_phase(values, errors):
    z = values[0] + 1j*values[1]
    radius = np.hypot(*errors)
    assert np.all(abs(z) > radius)
    return np.angle(z), np.arcsin(radius/abs(z))


def literal_tapes(rng):
    tapes = []
    for _ in range(32):
        word = []
        for _ in range(2*N):
            observed = []
            for _ in range(ATTEMPTS):
                value = int(rng.integers(4))
                observed.append(("+ stay", "- stay", "+ exchange", "- exchange")[value])
                if value >= 2:
                    break
            word.append(observed)
            if value < 2:
                break
        tapes.append(word)
    return tapes


def position_controls(rng):
    ports = []
    for parked in (False, True):
        for rail in (0, 1):
            pulse = np.zeros((N, 2))
            pulse[0, rail] = 1
            arrived = abs(translation(pulse, parked))**2
            target = 0 if parked else (1 if rail == 0 else N-1)
            assert arrived[target, rail] == 1.
            counts = count(rng, np.r_[1-VISIT**(2*N), VISIT**(2*N)*arrived.ravel()])
            assert counts[1+target*2+rail] == counts[1:].sum()
            ports.append(counts.tolist())
    return ports


def run_banks(rng, rails, losses, clear, gap, gap_interval):
    code = rails @ clear.conj()
    np.testing.assert_allclose(rails, code[..., None]*clear, atol=TOL, rtol=0)
    raw = {}
    programs = []
    phase_intervals = {}
    q_bounds = {}
    for k in WINDINGS:
        q = 2*pi*k/N
        wave = code[:, :, None, :]*np.exp(1j*q*np.arange(N))[None, None, :, None]/sqrt(N)
        entries = [(False, 0, False, wave)]
        for parked in (False, True):
            one = period(wave, gap, parked)
            two = period(one, gap, parked)
            entries.extend([(parked, 1, False, one), (parked, 2, False, two)])
            if not parked:
                entries.append((False, 2, True, two))
        for parked, time, copied, after in entries:
            slots = time*2*N
            tape = banks(rng, wave, after, losses, slots, copied)
            key = f"{k}/{int(parked)}/{time}/{int(copied)}"
            raw[key] = {name: counts.tolist() for name, counts in tape.items()}
            c, e = decode(tape["clock_X"], slots)
            x, x_error = decode(tape["space_X"], slots)
            y, y_error = decode(tape["space_Y"], slots)
            q_read, q_error = forecast_phase((x, y), (x_error, y_error))
            assert np.all(abs(q_read-q) <= q_error+TOL)
            if time == 0:
                assert np.all(abs(c-1.) <= e)
                q_bounds[k] = (q_read, q_error)
                continue
            if copied:
                assert np.all(abs(c) <= e)
                continue
            before_q, before_err = q_bounds[k]
            gamma = sum(gap_interval)/2
            gamma_error = (gap_interval[1]-gap_interval[0])/2
            measured_cos = np.cos(RUNGS*gamma)*np.cos(0. if parked else before_q)
            expected = measured_cos if time == 1 else 2*measured_cos**2-1.
            forecast_radius = time**2*(gamma_error + (0. if parked else before_err))
            assert np.all(abs(c-expected) <= e+forecast_radius)
            if time == 1 and not parked:
                phase_intervals[k] = np.arccos(np.clip(np.stack((c+e, c-e), axis=-1), -1., 1.)).tolist()
            eligible = SHOTS-int(tape["clock_X"][:, 0].sum())
            completed = int(tape["clock_X"][:, slots+1:].sum())
            assert abs(completed/eligible-VISIT**slots) <= signed_error(eligible, FAMILY)/2
            programs.append((abs(c-expected).max(), np.max(abs(q_read-q))))
    return {"counts": raw, "one_period_phase_intervals": phase_intervals,
            "max_clock_residual": float(max(x for x, _ in programs)),
            "max_spatial_residual_rad": float(max(x for _, x in programs))}


def run():
    sources = optical.open_sources()
    route_bytes = (GATEWAY.HERE/"gateway_sources.json.gz").read_bytes()
    assert sha256(route_bytes).hexdigest() == sources["gateway_sources_sha256"]
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_bytes))["routes"]}
    records = []
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    for bundle in sources["donors"]:
        route = routes[bundle["source"]]
        gate = route["gates"][route["selected_slot"]]
        peer = route["peer_excerpt"]
        left = gate["peer_port"]
        right = EXIT.choose_exit(gate, peer)[1]
        clear = GATEWAY.material(peer, right, 0)
        axis = np.eye(3)[np.argmin(abs(clear))]
        other = axis - (clear @ axis)*clear
        other /= np.linalg.norm(other)
        cycle = find_cycle(left, right)
        verify_contacts(cycle, clear, other)
        verify_coin(clear, other, EXIT.clock_frame(bundle["seam"])[0], bundle["gap"])
        data = {"source": bundle["source"], "peer_cell": peer["cell"], "cycle": cycle,
                "archived_word": GATEWAY.recoil.sphere.clock.rest.sphere.first_word(peer),
                "history": bundle["history"], "stations": []}
        for rng in labs:
            calibration = EXIT.store.calibrate(bundle["seam"], rng)
            interval = EXIT.local_gap(calibration)
            assert interval[0] <= bundle["gap"] <= interval[1]
            station = {"rung_calibration": calibration, "retry_examples": literal_tapes(rng),
                       "scheduled_link_checks": [
                           parity.rod(rng, (cycle[i], cycle[(i+1)%(2*N)])) for i in range(2*N)],
                       "zero_coin_positions": position_controls(rng), "launches": []}
            for rails, losses in zip(bundle["launches"], bundle["misses"], strict=True):
                station["launches"].append(run_banks(rng, rails, losses, clear, bundle["gap"], interval))
            data["stations"].append(station)
        records.append(data)
    assert len(records)*len(labs)*2*len(WINDINGS)*6*3*15 <= FAMILY
    return {**{key: value for key, value in sources.items() if key != "donors"},
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "seeds": SEEDS, "shots": SHOTS, "attempts_per_booking": ATTEMPTS, "donors": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = run()
    data = GATEWAY.held.encoded(results)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as stream:
            stream.write(gzip.compress(data, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Gateway cyclic clock records differ")
    for row in results["donors"]:
        print(row["source"], row["cycle"], [
            (bank["max_clock_residual"], bank["max_spatial_residual_rad"])
            for station in row["stations"] for bank in station["launches"]])


if __name__ == "__main__":
    main()
