"""Retain the optical wavelength ruler while refining the native material period."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..cyclic_optical_recoil import measure as optical
from ..gateway_cyclic_clock import measure as cyclic
from ..gateway_optical import source
from . import refined

HERE = Path(__file__).resolve().parent
SEEDS = (226789, 226801)
SETTINGS = tuple((m, sign) for m in (1, 2) for sign in (-1, 1))


def micro_ruler(rng):
    """Use the old loop endpoints but count both half-rod stops and old stops."""
    steps = 2 * optical.LENGTH
    wave = np.zeros(steps)
    wave[0] = 1.
    records = []
    for direction in (-1, 1):
        for elapsed in (1, 2, 13, 38, steps):
            result = rng.multinomial(optical.SHOTS, np.roll(wave, direction*elapsed))
            (receive,) = np.flatnonzero(result)
            records.append({"direction": direction, "launch": 0, "elapsed": elapsed,
                            "receive": int(receive), "counts": int(result[receive])})
    return {"steps": steps, "records": records}


def localized_pulses(rng, port_cycle):
    records = []
    for rail in (0, 1):
        wave = np.zeros((refined.N, 2))
        wave[0, rail] = 1.
        for stage in (0, 1):
            wave = refined.half_shift(wave, stage)
            ports = np.zeros(len(port_cycle))
            ports[refined.APERTURES[stage+1]] = abs(wave)**2
            elapsed = stage + 1
            held = (1-2.**-optical.CAP)**(refined.N*elapsed)
            counts = optical.draw(rng, np.r_[1-held, held*ports])
            assert (counts[1:] > 0).sum() == 1
            records.append({"rail": rail, "stroke": elapsed, "elapsed_microticks": elapsed,
                            "launch": port_cycle[rail], "counts": counts.tolist()})
    return records


def positive_population(rails, basis):
    admitted = np.einsum("ri,hrib->hrb", basis[[0, 2], :, 1].conj(), rails[:, [0, 2]])
    return float(np.vdot(admitted, admitted).real)


def half_standing(rng, gap, rails):
    half = refined.half_block(gap, 0)
    _, _, basis = refined.lines_and_basis(gap, 0)
    vectors = basis[[0, 2], :, 1]
    complete = (1-2.**-optical.CAP)**refined.N

    def return_phase(ticks):
        turned = np.linalg.matrix_power(half[[0, 2]], ticks)
        reads = np.einsum("ri,rij,rj->r", vectors.conj(), turned, vectors)
        np.testing.assert_allclose(reads[0], reads[1], atol=optical.TOL, rtol=0)
        return reads.conj().mean()

    return optical.frequency(rng, return_phase, complete*positive_population(rails, basis))


def verify_boundary_only(gap, m):
    phase, wave = refined.wave_at(2*np.pi*m/refined.N, 0.)
    front = cyclic.coin(wave, gap)
    rear = refined.half_shift(refined.half_shift(front, 0), 1)
    measured = cyclic.coin(rear, gap)
    coarse = optical.scatter.logical_block(gap, m)
    np.testing.assert_allclose(measured, np.einsum("roi,j->irjo", coarse, phase),
                               atol=refined.TOL, rtol=0)


def launch(rng, gap, rails, misses):
    full_probe = optical.frequency(rng, lambda t: np.exp(1j*refined.K*refined.UNIT*t), 1.)
    half_probe = optical.frequency(rng, lambda t: np.exp(1j*refined.K*refined.UNIT*t/2), 1.)
    half_line = half_standing(rng, gap, rails)
    outputs = {
        name: [optical.take_arm(rng, gap, rails, misses, m, sign, bench=bench)
               for m, sign in SETTINGS]
        for name, bench in (("coarse", optical.scatter), ("fine", refined))
    }
    relabelled = []
    for m, sign in SETTINGS:
        verify_boundary_only(gap, sign*m)
        _, basis = optical.scatter.free_lines(gap, sign*m)
        complete = (1-2.**-optical.CAP)**(2*refined.N)
        clock = optical.material_clock(rng, gap, sign*m, 1, complete*positive_population(rails, basis), False)
        relabelled.append({"magnitude": m, "orientation": sign, "clock": clock})
    return {**outputs, "half_standing": half_line, "full_probe": full_probe,
            "half_probe": half_probe, "relabelled": relabelled}


def run():
    sources = source.open_sources()
    held = sources.pop("donors")
    prior = gzip.decompress((optical.HERE/"records.json.gz").read_bytes())
    pinned = json.loads(prior)
    assert all(pinned[key] == value for key, value in sources.items())
    gateway = source.gateway
    routes = {tuple(row["source"]): row for row in json.loads(
        gzip.decompress((gateway.HERE/"gateway_sources.json.gz").read_bytes()))["routes"]}
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    packets = []
    for donor, row in zip(held, pinned["donors"], strict=True):
        assert row["source"] == list(donor["source"])
        assert row["history"] == [list(event) for event in donor["history"]]
        ports = tuple(row["cycle"])
        assert ports == cyclic.find_cycle(*ports[:2])
        peer = routes[donor["source"]]["peer_excerpt"]
        clear = gateway.material(peer, ports[1], 0)
        axis = np.eye(3)[np.argmin(abs(clear))]
        other = axis - (clear @ axis)*clear
        other /= np.linalg.norm(other)
        modes, gap = source.exit_fringe.clock_frame(donor["seam"])
        np.testing.assert_allclose(gap, donor["gap"], atol=refined.TOL, rtol=0)
        cyclic.verify_contacts(ports, clear, other)
        for coin_gap in (gap, gap/2):
            cyclic.verify_coin(clear, other, modes, coin_gap)
        packet = {key: row[key] for key in ("source", "cycle", "history")}
        packet["stations"] = [{
            "ruler": optical.ruler(rng), "micro_ruler": micro_ruler(rng), "pulses": localized_pulses(rng, ports),
            "launches": [launch(rng, gap, rails, misses)
                         for rails, misses in zip(donor["launches"], donor["misses"], strict=True)],
        } for rng in rngs]
        packets.append(packet)
    return {**sources, "prior_sha256": sha256(prior).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "K": refined.K, "length": optical.LENGTH, "shots": optical.SHOTS, "clock_shots": optical.CLOCK_SHOTS,
            "cap": optical.CAP, "stages": optical.STAGES, "family": optical.FAMILY,
            "seeds": SEEDS, "donors": packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the deterministic refinement receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE/"records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "refinement counts differ from replay"
    print(f"2 source-matched refinements, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
