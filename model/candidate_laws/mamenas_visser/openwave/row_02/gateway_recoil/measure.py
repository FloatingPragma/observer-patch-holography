"""Read phase recoil, a supplied guide clock, and native outcomes on the same gateway charge."""

import argparse
import gzip
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase_transfer
from ..gateway_exit_continuation import measure as continuation
from ..gateway_exit_fringe import measure as exit_fringe

HERE = Path(__file__).resolve().parent
SHOTS = 2**25
FAMILY = 2**22
SEEDS = (225163, 225167)
KICK = pi / 4
TOL = 2e-12
SETTINGS = {"positive": KICK, "zero": 0., "negative": -KICK}
MARK, CLEAR = continuation.MARK, continuation.CLEAR
WIDTHS = {
    "charge_x": 3, "charge_y": 3, "reference_x": 3, "reference_y": 3,
    "guide_clock": 3, "copied_y": 5, "local_clock": 7,
}


def norm2(wave):
    return float(np.vdot(wave, wave).real)


def quadrature(left, right, plate=1):
    return np.array([norm2(left + plate * right), norm2(left - plate * right)]) / 2


def clock_read(wave, exchanged, duration, setting=1):
    delayed = ((wave + exchanged) + np.exp(-1j * duration) * (wave - exchanged)) / 2
    return np.array([norm2(wave + setting * delayed), norm2(wave - setting * delayed)]) / 4


def calibrate(rng):
    outputs = {}
    for label, parity in (("symmetric", 1), ("antisymmetric", -1)):
        standard = np.array([1., parity]) / sqrt(2)
        outputs[label] = {}
        for name, duration in (("zero", 0.), ("half", pi/2), ("full", pi)):
            outputs[label][name] = [
                phase_transfer.bank(rng, clock_read(standard, standard[::-1], duration, plate), SHOTS).tolist()
                for plate in (1, -1j)
            ]
    return outputs


def read_release(release, kick, modes, next_host, next_edge):
    shifted = release.copy()
    phasor = np.exp(1j * kick)
    shifted[CLEAR] *= phasor
    left, right = shifted[MARK], shifted[CLEAR].T
    mass = norm2(release)
    ref = np.array([1, phasor.conjugate()]) / sqrt(2)
    copied = np.concatenate([quadrature(left, np.zeros_like(left), -1j),
                             quadrature(np.zeros_like(right), right, -1j)])
    orbital = modes.conj().T
    local = np.concatenate([(abs(orbital @ arm)**2).sum(axis=1) for arm in (left, right)])
    measures = {
        "charge_x": quadrature(left, right),
        "charge_y": quadrature(left, right, -1j),
        "reference_x": mass * quadrature(ref[:1], ref[1:]),
        "reference_y": mass * quadrature(ref[:1], ref[1:], -1j),
        "guide_clock": clock_read(shifted, shifted.T, pi),
        "copied_y": copied,
        "local_clock": local,
    }
    if next_host is not None:
        measures["onward"] = continuation.onward(shifted, next_host, next_edge, "defer")[0, :, 1:].flatten()
    for values in measures.values():
        np.testing.assert_allclose(values.sum(), mass, atol=TOL, rtol=0)
    return measures


def release_laws(setup, exit_host, edge, next_host, next_edge):
    u, v, host, _, first, _, hops, _ = setup
    modes, _ = exit_fringe.clock_frame(edge)
    widths = WIDTHS if next_host is None else {**WIDTHS, "onward": 7}
    launches = []
    for theta in (1j, -1j):
        history = []
        laws = {name: {meter: [] for meter in widths} for name in SETTINGS}
        for event, missed, mark, _ in gateway.transport_branches(u, v, host, theta, first, hops, "retained"):
            history.append(event)
            if mark is None:
                for parts in laws.values():
                    for meter, width in widths.items():
                        parts[meter].append(np.r_[missed, np.zeros(width - 1)])
                continue
            release, _ = continuation.after_exit(mark, exit_host, edge, 1j)
            for name, kick in SETTINGS.items():
                measured = read_release(release, kick, modes, next_host, next_edge)
                for meter, values in measured.items():
                    laws[name][meter].append(np.r_[0., values])
        for meters in laws.values():
            for meter, values in meters.items():
                meters[meter] = np.array(values)
                np.testing.assert_allclose(meters[meter].sum(), 1., atol=TOL, rtol=0)
            for invariant in ("local_clock", "onward") if next_host is not None else ("local_clock",):
                np.testing.assert_allclose(meters[invariant], laws["zero"][invariant], atol=TOL, rtol=0)
        if launches:
            assert history == launches[0][0]
        launches.append((history, laws))
    return history, [laws for _, laws in launches]


def banks(rng, laws):
    return [
        {name: {meter: phase_transfer.bank(rng, law, SHOTS).tolist() for meter, law in meters.items()}
         for name, meters in launch.items()}
        for launch in laws
    ]


def run():
    formation = gzip.decompress((phase_transfer.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    routes = (gateway.HERE / "gateway_sources.json.gz").read_bytes()
    earlier = (exit_fringe.HERE / "records.json.gz").read_bytes()
    ledger = json.loads(gzip.decompress(earlier))
    assert sha256(formation).hexdigest() == phase_transfer.EXCERPT
    assert sha256(routes).hexdigest() == ledger["routes_sha256"]
    route_map = {tuple(row["source"]): row for row in json.loads(gzip.decompress(routes))["routes"]}
    exit_map = {tuple(row["source"]): row for row in ledger["donors"]}
    labs = [[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)] for seed in SEEDS]
    calibration = [calibrate(rng) for rng, _ in labs]
    donors = []
    coordinates = 2**15  # Allow simultaneous conditional means as well as every raw cell.
    for level, windows in json.loads(formation)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = gateway.recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                ready = exit_map[key]
                row = {"source": key}
                donors.append(row)
                if "refusal" in ready:
                    row["refusal"] = ready["refusal"]
                    continue
                route = route_map[key]
                peer = route["peer_excerpt"]
                previous = route["gates"][route["selected_slot"]]["peer_port"]
                receiver = ready["exit_port"]
                edge = tuple(ready["exit_seam"])
                onward = continuation.choose_next(peer, receiver, previous)
                next_host = gateway.material(peer, onward, 0) if onward is not None else None
                next_edge = tuple(sorted((receiver, onward))) if onward is not None else None
                setup = gateway.route_setup(donor, route)
                history, laws = release_laws(setup, gateway.material(peer, receiver, 0), edge, next_host, next_edge)
                assert json.loads(json.dumps(history)) == ready["history"]
                row.update(history=history, onward_port=onward, exit_seam=edge,
                           stations=[banks(rng, laws) for _, rng in labs])
                coordinates += len(labs) * sum(
                    law.size for launch in laws for meters in launch.values() for law in meters.values()
                )
    assert len(donors) == len(exit_map) == 240 and coordinates <= FAMILY
    return {"formation_excerpt_sha256": phase_transfer.EXCERPT, "gateway_sources_sha256": sha256(routes).hexdigest(),
            "earlier_exit_sha256": sha256(earlier).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "family": FAMILY, "phase": KICK, "guide_unit_gap": 1., "seeds": SEEDS,
            "clock_calibrations": calibration, "donors": donors}


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the deterministic count receipt")
    args = parser.parse_args()
    data = run()
    raw = encode(data)
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "saved counts differ from replay"
    print(f"{len(data['donors'])} held donors, {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
