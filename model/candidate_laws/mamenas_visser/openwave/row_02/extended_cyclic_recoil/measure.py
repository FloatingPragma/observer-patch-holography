"""Compare optical recoil on a separate native route and the held aperture."""

import argparse
import gzip
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ..cyclic_optical_recoil import measure as optical
from ..cyclic_recoil_refinement import measure as refinement
from ..gateway_cyclic_clock import measure as cyclic
from ..gateway_native_parity import measure as tag
from ..gateway_optical import source
from ..native_recoil_records.measure import READS
from . import extended, route

HERE = Path(__file__).resolve().parent
SEEDS = (226909, 226921)
MICROSTEPS = 4 * optical.LENGTH
ROUTES = HERE / "routes.json.gz"


def timed_pulse(rng, launch, direction, elapsed):
    pulse = np.zeros(MICROSTEPS)
    pulse[launch] = 1
    counts = rng.multinomial(optical.SHOTS, np.roll(pulse, direction*elapsed))
    (receive,) = np.flatnonzero(counts)
    return {"direction": direction, "launch": launch, "receive": int(receive),
            "elapsed": elapsed, "counts": int(counts[receive])}


def quarter_ruler(rng):
    return {"steps": MICROSTEPS, "records": [
        timed_pulse(rng, 0, direction, elapsed)
        for direction in (-1, 1) for elapsed in (1, 2, 4, 28, 76, MICROSTEPS)
    ]}


def fixtures(rng, ports):
    results = {}
    for name, spacing in (("held", 2), ("extended", 1)):
        markers = {0: ports[0], spacing: ports[1]}
        records = []
        for start, direction in ((0, 1), (spacing, -1)):
            pulse = timed_pulse(rng, start, direction, spacing)
            stop = pulse["receive"]
            records.append({"ports": [markers[start], markers[stop]], "elapsed_microticks": pulse["elapsed"],
                            "launch_marker": start, "receive_marker": stop, "counts": pulse["counts"]})
        results[name] = records
    return results


def phase_links(rng, ports):
    count = len(ports)
    records = []
    for m in (1, 2):
        light = np.exp(1j*extended.K*m*extended.UNIT*np.arange(count)/4)
        for a in range(0, count, 2):
            b = (a+2) % count
            cross = light[a].conj()*light[b]
            records.append({"edge": [ports[a], ports[b]], "magnitude": m,
                            "quadratures": optical.signed(rng, cross, 1., optical.SHOTS)})
    return records


def localized_pulses(rng):
    records = []
    for rail in (0, 1):
        wave = np.zeros((extended.N, 2))
        wave[0, rail] = 1.
        for steps in (1, 2):
            wave = extended.half_shift(wave)
            complete = (1-2.**-optical.CAP)**(2*extended.N*steps)
            counts = optical.draw(rng, np.r_[1-complete, complete*abs(wave.ravel())**2])
            records.append({"rail": rail, "half_steps": steps, "elapsed_microticks": 2*steps,
                            "counts": counts.tolist()})
    return records


def orbital_reads(rng, mark, misses, complete):
    mass = (abs(mark)**2).sum(axis=(1, 2))
    records = {}
    for name, basis in READS.items():
        clicks = abs(np.einsum("ij,hjb->hib", basis, mark))**2
        records[name] = optical.draw(rng, np.column_stack((misses, (1-complete)*mass,
                                                           complete*clicks.sum(axis=-1)))).tolist()
    return records


def transfer_reads(rng, ports, rails, misses):
    mark = rails[:, :, 0, :] + 1j*rails[:, :, 1, :]
    np.testing.assert_allclose((abs(mark)**2).sum(axis=(1, 2)), (abs(rails)**2).sum(axis=(1, 2, 3)),
                               atol=extended.TOL, rtol=0)
    reports = {"baseline": orbital_reads(rng, mark, misses, 1.)}
    for rail, label in ((0, "left"), (1, "right")):
        packet = np.zeros((*mark.shape, extended.N, 2), complex)
        packet[..., 0, rail] = mark
        for steps in range(1, extended.N):
            packet = extended.half_shift(packet)
            marginal = (abs(packet)**2).sum(axis=(0, 1, 2)).ravel()
            (idx,) = np.flatnonzero(marginal)
            target = ports[idx]
            if target[0] != ports[rail][0]:
                j, direction = divmod(int(idx), 2)
                received = packet[..., j, direction]
                np.testing.assert_allclose(received, mark, atol=extended.TOL, rtol=0)
                complete = (1-2.**-optical.CAP)**(2*extended.N*steps)
                reports[label] = {"half_steps": steps, "destination": target,
                                  "reads": orbital_reads(rng, received, misses, complete)}
                break
        else:
            raise ValueError("The marked pulse never reached a second owner")
    return reports


def half_standing(rng, gap, rails):
    half = extended.half_block(gap, 0)
    _, _, basis = extended.lines_and_basis(gap, 0)
    vectors = basis[[0, 2], :, 1]
    complete = (1-2.**-optical.CAP)**(extended.PERIOD_BOOKINGS//2)

    def phase(ticks):
        held = np.linalg.matrix_power(half[[0, 2]], ticks)
        reads = np.einsum("ri,rij,rj->r", vectors.conj(), held, vectors)
        np.testing.assert_allclose(reads[0], reads[1], atol=extended.TOL, rtol=0)
        return reads.conj().mean()

    return optical.frequency(rng, phase, complete*refinement.positive_population(rails, basis))


def launch(rng, gap, ports, rails, misses):
    photon = extended.K * extended.UNIT
    return {
        "full_probe": optical.frequency(rng, lambda t: np.exp(1j*photon*t), 1.),
        "half_probe": optical.frequency(rng, lambda t: np.exp(1j*photon*t/2), 1.),
        "half_standing": half_standing(rng, gap, rails),
        "extended": [optical.take_arm(rng, gap, rails, misses, m, sign, bench=extended)
                     for m, sign in refinement.SETTINGS],
        "source_reads": transfer_reads(rng, ports, rails, misses),
        "alias": {"held": optical.material_winding(rng, 3, 1.-misses.sum()),
                  "extended": optical.material_winding(rng, 3, 1.-misses.sum(), bench=extended)},
    }


def run(route_bytes):
    sources = source.open_sources()
    held = sources.pop("donors")
    prior = gzip.decompress((refinement.HERE/"records.json.gz").read_bytes())
    pinned = json.loads(prior)
    assert all(pinned[key] == value for key, value in sources.items())
    rows = json.loads(route_bytes)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    packets = []
    for donor, before, current in zip(held, pinned["donors"], rows, strict=True):
        assert current["source"] == before["source"] == list(donor["source"])
        assert before["history"] == [list(event) for event in donor["history"]]
        ports = current["cycle"]
        assert [port for _, port in ports[:2]] == before["cycle"][:2]
        owner = next(row for row in current["owners"] if row["cell"] == current["peer_cell"])
        clear = source.gateway.material(owner, ports[1][1], 0)
        axis = np.eye(3)[np.argmin(abs(clear))]
        other = axis - (clear @ axis)*clear
        other /= np.linalg.norm(other)
        modes, gap = source.exit_fringe.clock_frame(donor["seam"])
        np.testing.assert_allclose(gap, donor["gap"], atol=extended.TOL, rtol=0)
        extended.verify_contacts(current, clear, other)
        cyclic.verify_coin(clear, other, modes, gap/2)
        stations = [{
            "ruler": optical.ruler(rng), "quarter_ruler": quarter_ruler(rng), "fixtures": fixtures(rng, ports),
            "phase_links": phase_links(rng, ports),
            "keyed": [tag.rod(rng, pair) for pair in pairwise([*ports, ports[0]])],
            "pulses": localized_pulses(rng),
            "launches": [launch(rng, gap, ports, rails, misses)
                         for rails, misses in zip(donor["launches"], donor["misses"], strict=True)],
        } for rng in rngs]
        packets.append({"source": before["source"], "history": before["history"], "cycle": ports, "stations": stations})
    return {**sources, "route_sha256": sha256(route_bytes).hexdigest(),
            "prior_sha256": sha256(prior).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "K": extended.K, "length": optical.LENGTH, "shots": optical.SHOTS, "clock_shots": optical.CLOCK_SHOTS,
            "cap": optical.CAP, "stages": optical.STAGES, "family": optical.FAMILY,
            "seeds": SEEDS, "donors": packets}


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the native route and count receipts")
    parser.add_argument("--archive", type=Path, help="re-read archived route bytes from the mounted source")
    args = parser.parse_args()
    if args.archive is not None:
        verified = encode(route.load_routes(args.archive))
        if args.write and not ROUTES.exists():
            ROUTES.write_bytes(gzip.compress(verified, mtime=0))
        else:
            assert gzip.decompress(ROUTES.read_bytes()) == verified, "mounted routes differ from the pinned archive"
    raw = encode(run(gzip.decompress(ROUTES.read_bytes())))
    path = HERE/"records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "extended recoil counts differ from replay"
    print(f"2 extended native cycles, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
