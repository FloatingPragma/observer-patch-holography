"""Return both actual exit payloads through the archived retained gateway."""

import argparse
import gzip
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...clock_readout import signed_error
from ..gateway_optical import source as optical

HERE = Path(__file__).resolve().parent
GATEWAY = optical.gateway
EXIT = optical.exit_fringe
RELEASE = optical.continuation
NATIVE = GATEWAY.recoil.law
MARK, CLEAR = optical.MARK, optical.CLEAR
TOL = 2e-12
SEEDS = (228613, 228647)
SHOTS = 2**33
FAMILY = 2**18
PATHS = {
    "12": ((2, 13), (2, 3), (12, 13), (2, 13), (13, 19), (13, 17), (2, 13)),
    "13": ((3, 12), (2, 3), (12, 17), (3, 12), (12, 19), (12, 13), (3, 12)),
}
READS = tuple(f"{record}/{clear}" for record in ("site_a", "site_b", "X+", "X-")
              for clear in ("upper", "lower", "other"))
STAYS = tuple(prefix + sign + " stay"
              for i in range(7) for tape in product("+-", repeat=i)
              for prefix in ("".join(tape),) for sign in "+-")
HITS = tuple("".join(tape) for tape in product("+-", repeat=7))
DIRECT = 1 + len(STAYS)
RETURNED = DIRECT + len(READS)
TERMINAL = (("earlier_loss",) + STAYS + tuple(f"reference/{read}" for read in READS)
            + tuple(f"{tape}/{read}" for tape in HITS for read in READS))
ARMS = ("reference", "return", "reset_clear", "reset_mark", "fresh")


def norm(wave):
    return float(np.vdot(wave, wave).real)


def exchange(pair, reverse=False):
    return (pair + (1j if reverse else -1j)*pair.T)/sqrt(2)


def exit_pulse(pair, rotation, reverse=False):
    first = exchange(pair, reverse)
    first[CLEAR] = -1j*(first[CLEAR] @ rotation.conj()) if reverse else 1j*(first[CLEAR] @ rotation.T)
    return exchange(first, reverse)


def embed(tensor):
    pair = np.zeros((6, 6), complex)
    pair[MARK] = tensor
    return pair


def extract(pair, turn):
    original = exit_pulse(pair, turn, reverse=True)
    np.testing.assert_allclose(original, embed(original[MARK]), atol=TOL, rtol=0)
    np.testing.assert_allclose(exit_pulse(original, turn), pair, atol=TOL, rtol=0)
    return original[MARK]


@cache
def calibrated_turns(edge, sign):
    actual = GATEWAY.endpoint_turns(edge, sign)
    contrast = sqrt(2) if sign == "-" else 0.
    p, q = edge
    estimates = []
    for directions in NATIVE.port_vectors():
        x, y = directions[[p, q]]
        axis = -NATIVE.THETA*(contrast*(x+y)/4 + contrast**2*np.cross(x, y)/8)
        estimates.append(Rotation.from_rotvec(axis).as_matrix())
    np.testing.assert_allclose(actual, estimates, atol=TOL, rtol=0)
    return tuple(estimates)


def booked_path(tags, payloads, path, donor_cell, peer_cell, gate):
    ports = list(range(len(tags)))
    trace = []
    endpoints = tuple(payloads)
    for source, target in path:
        left, right = ports[source], ports[target]
        sectors = tags[left], tags[right]
        assert sectors[0] != sectors[1]
        if source//12 == target//12:
            edge = tuple(sorted((source % 12, target % 12)))
            assert edge in NATIVE.LABELLING
        else:
            assert (source, target) == (gate["port"], 12 + gate["peer_port"])
            edge = (source, target % 12)
            if donor_cell > peer_cell:
                edge = edge[::-1]
        trace.append({"ports": (source, target), "sectors": sectors, "labels": edge,
                      "payloads": [payloads.index(item) for item in (left, right) if item in payloads]})
        ports[source], ports[target] = right, left
        endpoints = tuple(ports.index(member) for member in payloads)
    assert all(port < 12 for port in endpoints)
    assert tuple(sorted(endpoints)) in NATIVE.LABELLING
    return trace, endpoints


def verify_contact(block, edge, sign, sectors):
    """Check the selected full two-port stock, not only the sector permutation."""
    s = 1 if sign == "+" else -1
    u = GATEWAY.endpoint_turns(edge, sign)
    arr = np.zeros((6, 6), complex)
    positions = tuple(slice(sector*3, (sector+1)*3) for sector in sectors)
    arr[positions] = block
    turn = RELEASE.full_turn(edge, sign)
    out = turn @ ((arr + s*arr.T)/2) @ turn.T
    wanted = s * u[sectors[1]] @ block.T @ u[sectors[0]].T / 2
    np.testing.assert_allclose(out[positions[::-1]], wanted, atol=TOL, rtol=0)
    np.testing.assert_allclose(norm(out[positions[::-1]]), norm(block)/4, atol=TOL, rtol=0)
    np.testing.assert_allclose(norm(out[positions]), norm(block)/4, atol=TOL, rtol=0)
    fresh = turn @ arr @ turn.T
    np.testing.assert_allclose(fresh[positions[::-1]], 0., atol=TOL, rtol=0)


def transfer_frames(trace):
    frames = []
    target = np.array([[1, 0, 1j], [1j, 1, .3], [.2, 0, 0]]) / 3
    for step in trace:
        for sign in "+-":
            for block in np.eye(9).reshape(9, 3, 3):
                verify_contact(block, step["labels"], sign, step["sectors"])
    for tape in HITS:
        action, reference = [np.eye(3) for _ in range(2)], [np.eye(3) for _ in range(2)]
        for step, sign in zip(trace, tape, strict=True):
            edge = step["labels"]
            real = GATEWAY.endpoint_turns(edge, sign)
            read = calibrated_turns(edge, sign)
            for payload in step["payloads"]:
                sector = 1 - payload
                action[payload] = real[sector] @ action[payload]
                reference[payload] = read[sector] @ reference[payload]
        mark, clear = [z.T @ u for z, u in zip(reference, action, strict=True)]
        np.testing.assert_allclose(mark, np.eye(3), atol=TOL, rtol=0)
        np.testing.assert_allclose(clear, np.eye(3), atol=TOL, rtol=0)
        after = action[0] @ target @ action[1].T
        np.testing.assert_allclose(reference[0].T @ after @ reference[1], target, atol=TOL, rtol=0)
        frames.append((mark, clear))
    return frames


def probe_frame(host):
    axis = np.eye(3)[np.argmin(abs(host))]
    companion = axis - np.vdot(host, axis)*host
    companion /= np.linalg.norm(companion)
    upper = (host + 1j*companion)/sqrt(2)
    lower = upper.conj()
    third = np.cross(host.real, companion.real)
    readers = np.stack((upper, lower, third)).conj()
    np.testing.assert_allclose(readers @ readers.conj().T, np.eye(3), atol=TOL, rtol=0)
    plane = np.outer(host, host.conj()) + np.outer(companion, companion.conj())
    coupling = np.outer(host, companion.conj()) + np.outer(companion, host.conj())
    pulses = [np.eye(3) + (1/sqrt(2)-1)*plane + sign*1j*coupling/sqrt(2)
              for sign in (1, -1)]
    for pulse, expected in zip(pulses, (upper, lower), strict=True):
        np.testing.assert_allclose(pulse.conj().T @ pulse, np.eye(3), atol=TOL, rtol=0)
        np.testing.assert_allclose(pulse @ host, expected, atol=TOL, rtol=0)
    return readers, (upper, lower), pulses


def detector(pair, clear_reader):
    left = pair[MARK] @ clear_reader.T
    right = pair[CLEAR].T @ clear_reader.T
    rows = np.stack((left, right, (left+right)/sqrt(2), (left-right)/sqrt(2)))
    return np.sum(abs(rows)**2, axis=1).ravel()/2


def reset_second(carried, replacement):
    """Reprepare the second factor and keep the first factor's reduced readout."""
    columns = np.argmax(np.sum(abs(carried)**2, axis=1), axis=1)
    witness = carried[np.arange(len(columns)), :, columns]
    weight = np.sum(abs(carried)**2, axis=(1, 2))
    rescale = np.sqrt(weight / np.sum(abs(witness)**2, axis=1))
    reset = rescale[:, None, None]*witness[:, :, None]*replacement[None, None, :]
    np.testing.assert_allclose(reset @ reset.conj().transpose(0, 2, 1),
                               carried @ carried.conj().transpose(0, 2, 1), atol=TOL, rtol=0)
    return reset


def rates(challenged, host, reader, source_turn, dest_turn, align, frames, arm):
    if arm == "reference":
        return detector(exit_pulse(embed(challenged), source_turn), reader)[None, :]
    mark_maps, clear_maps = np.array(frames).transpose(1, 0, 2, 3)
    carried = mark_maps @ challenged @ clear_maps.transpose(0, 2, 1)
    if arm == "reset_clear":
        carried = reset_second(carried, host)
    if arm == "reset_mark":
        carried = reset_second(carried.swapaxes(1, 2), np.array([1., 0., 0.])).swapaxes(1, 2)
    laws = [detector(exit_pulse(embed(align @ payload), dest_turn), reader) for payload in carried]
    return np.array(laws)


def compile_laws(bundle, host, trace, dest_edge):
    reader, challenges, pulses = probe_frame(host)
    source_modes, source_gap = EXIT.clock_frame(bundle["seam"])
    dest_modes, dest_gap = EXIT.clock_frame(dest_edge)
    source_turn = GATEWAY.endpoint_turns(bundle["seam"], "-")[1]
    dest_turn = GATEWAY.endpoint_turns(dest_edge, "-")[1]
    align = dest_modes @ source_modes.conj().T
    np.testing.assert_allclose(source_gap, dest_gap, atol=TOL, rtol=0)
    np.testing.assert_allclose(dest_turn @ align, align @ source_turn, atol=TOL, rtol=0)
    frames = transfer_frames(trace)
    losses = np.array([4.**(-len(key.split()[0])) for key in STAYS])
    np.testing.assert_allclose(losses.sum()+len(HITS)*4.**-7, 1., atol=TOL, rtol=0)
    bank = np.zeros((2, 2, len(ARMS), len(bundle["history"]), len(TERMINAL)))
    for i, (rails, prior) in enumerate(zip(bundle["launches"], bundle["misses"], strict=True)):
        bank[i, :, :, :, 0] = prior
        for h, (encoded, event) in enumerate(zip(rails, bundle["history"], strict=True)):
            if event[-1] != "arrival":
                continue
            pair = optical.from_rails(encoded, source_modes)
            tensor = extract(pair, source_turn)
            mass = norm(tensor)
            np.testing.assert_allclose(tensor, np.outer(tensor @ host.conj(), host), atol=TOL, rtol=0)
            for j, pulse in enumerate(pulses):
                challenged = tensor @ pulse.T
                earlier = rates(challenged, host, reader, source_turn, dest_turn,
                                align, frames, "reference")
                bank[i, j, 0, h, DIRECT:RETURNED] = earlier.ravel()
                for a, arm in enumerate(ARMS[1:-1], start=1):
                    moved = rates(challenged, host, reader, source_turn, dest_turn,
                                  align, frames, arm)
                    if arm == "return":
                        np.testing.assert_allclose(moved, np.broadcast_to(earlier, moved.shape), atol=TOL, rtol=0)
                    bank[i, j, a, h, 1:DIRECT] = mass*losses
                    bank[i, j, a, h, RETURNED:] = moved.ravel()*4.**-7
                bank[i, j, -1, h, 1:3] = mass/2
    np.testing.assert_allclose(bank.sum(axis=(-1,-2)), 1., atol=TOL, rtol=0)
    return bank, reader, challenges


def count(rng, probabilities):
    p = np.maximum(probabilities.ravel(), 0.)
    p[p < 1e-22] = 0.
    return rng.multinomial(SHOTS, p/p.sum()).reshape(probabilities.shape)


def summarize(after, signs):
    pos = after[:, :2].sum()
    fringe = after[:, 2:].sum()
    total = int(pos+fringe)
    row = (float(signs @ after[:, 1].sum(axis=-1)/pos),
           float((after[:, 2].sum()-after[:, 3].sum())/fringe),
           float((after[:, :, 0].sum()-after[:, :, 1].sum())/total))
    errors = tuple(signed_error(int(n), FAMILY) for n in (pos, fringe, total))
    return np.array(row), np.array(errors)


def observe(rng, bank, history, reader, challenges):
    standards = [(rng.multinomial(SHOTS, np.round(abs(reader @ c)**2, 14))).tolist()
                 for c in challenges]
    assert standards == [[SHOTS, 0, 0], [0, SHOTS, 0]]
    signs = np.array([1 if row[1] == "+" else -1 for row in history])
    stats = np.zeros((2, 2, 4, 2, 3))
    arrivals = []
    records = {}
    for i, j, a in np.ndindex(bank.shape[:3]):
        data = count(rng, bank[i, j, a])
        used = np.flatnonzero(data)
        records[f"{i}/{j}/{ARMS[a]}"] = np.column_stack((used, data.ravel()[used])).tolist()
        eligible = SHOTS-int(data[:, 0].sum())
        if a == 4:
            assert not data[:,3:].any()
            continue
        if a == 0:
            assert not data[:, 1:DIRECT].any() and not data[:, RETURNED:].any()
            after = data[:, DIRECT:RETURNED].reshape(len(signs), 4, 3)
            assert int(after.sum()) == eligible
        else:
            assert not data[:, DIRECT:RETURNED].any()
            returned = data[:, RETURNED:].reshape(len(signs), len(HITS), 4, 3)
            end = int(returned.sum())
            rate = end/eligible
            assert abs(rate-1/128) <= signed_error(eligible, FAMILY)/2
            by_tape = returned.sum(axis=(0, 2, 3))
            assert np.max(abs(by_tape/end-1/128)) <= signed_error(end, FAMILY)/2
            after = returned.sum(axis=1)
            if a == 1:
                arrivals.append(rate)
        stats[i, j, a] = summarize(after, signs)
    observed, error = stats[..., 0, :], stats[..., 1, :]
    assert np.all(abs(observed[:, :, 1, :]-observed[:, :, 0, :]) <= error[:, :, 0, :]+error[:, :, 1, :])
    launch = observed[1, :, 1, 0]-observed[0, :, 1, 0]
    launch_lo = launch-error[:, :, 1, 0].sum(axis=0)
    assert launch_lo.min() > 0
    assert np.all(abs(observed[1, :, 3, 0]-observed[0, :, 3, 0]) <= error[:, :, 3, 0].sum(axis=0))
    assert np.all(abs(observed[:, :, 2, 2]) <= error[:, :, 2, 2])
    assert np.all(observed[:, 0, 1, 2] == 1) and np.all(observed[:, 1, 1, 2] == -1)
    assert np.all(abs(observed[:, :, 2, 1]-observed[:, :, 1, 1]) <= error[:, :, 2, 1]+error[:, :, 1, 1])
    return {"standards": standards, "counts": records}, {
        "return_fraction": [min(arrivals), max(arrivals)],
        "position_contrast_lower_99": float(launch_lo.min()),
        "late_fringe_lower_99": float((observed[:, :, 1, 1]-error[:, :, 1, 1]).min()),
        "clear_signed_fidelity_lower_99": float(1-error[:, :, 1, 2].max()),
        "clear_reset_signed_upper_99": float((abs(observed[:, :, 2, 2])+error[:, :, 2, 2]).max()),
    }


def run():
    sources = optical.open_sources()
    formation = gzip.decompress((optical.phase.DONOR_PACKAGE/"sources.json.gz").read_bytes())
    route_bytes = (GATEWAY.HERE/"gateway_sources.json.gz").read_bytes()
    assert sha256(formation).hexdigest() == sources["formation_excerpt_sha256"]
    assert sha256(route_bytes).hexdigest() == sources["gateway_sources_sha256"]
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(route_bytes))["routes"]}
    archives = json.loads(formation)["levels"]
    outcomes = []
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    marks = GATEWAY.recoil.sphere.clock.rest.sphere.first_word
    for bundle in sources["donors"]:
        level, home, start = bundle["source"]
        route = routes[bundle["source"]]
        gate = route["gates"][route["selected_slot"]]
        peer = route["peer_excerpt"]
        donor = next(d for w in archives[level] for d in w["donors"] if d["cell"] == home)
        original = list(marks(donor))
        assert original[start] == 1 and sum(original) == 1
        original[start] = 0
        here = list(marks(peer))
        first = gate["peer_port"]
        clear_port = EXIT.choose_exit(gate, peer)[1]
        assert here[first] == here[clear_port] == 0
        here[first] = 1
        tags = original+here
        source_ports = (first+12, clear_port+12)
        trace, ports = booked_path(tags, source_ports, PATHS[level], home, peer["cell"], gate)
        edge = tuple(sorted(ports))
        host = GATEWAY.material(peer, clear_port, 0).astype(complex)
        bank, reader, challenge = compile_laws(bundle, host, trace, edge)
        stations = []
        for rng in labs:
            src_clock = EXIT.store.calibrate(bundle["seam"], rng)
            dst_clock = EXIT.store.calibrate(edge, rng)
            left, right = EXIT.local_gap(src_clock), EXIT.local_gap(dst_clock)
            assert max(left[0],right[0]) < min(left[1],right[1])
            records, summary = observe(rng, bank, bundle["history"], reader, challenge)
            stations.append({**records, "summary": summary, "source_clock": src_clock, "return_clock": dst_clock})
        outcomes.append({"source": bundle["source"], "remote_cell": peer["cell"], "history": bundle["history"],
                         "input_word": tags, "source_ports": source_ports, "output_ports": ports, "route": trace,
                         "stations": stations})
    assert len(outcomes)*len(labs)*4*len(ARMS)*(25+len(HITS)) <= FAMILY
    return {**{k: v for k, v in sources.items() if k != "donors"},
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "seeds": SEEDS, "shots": SHOTS, "terminal_codes": TERMINAL, "donors": outcomes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = GATEWAY.held.encoded(result)
    path = HERE/"records.json.gz"
    if args.write:
        with path.open("xb") as stream:
            stream.write(gzip.compress(data, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Dual gateway return records differ")
    for row in result["donors"]:
        print(row["source"], [station["summary"] for station in row["stations"]])


if __name__ == "__main__":
    main()
