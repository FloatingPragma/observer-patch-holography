"""Read a joint work-store record and independent material clocks on held recoils."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..cyclic_optical_recoil import measure as optical
from ..extended_cyclic_recoil import extended, measure as prior_acquisition
from ..gateway_optical import source
from . import program

HERE = Path(__file__).resolve().parent
SEEDS = (227039, 227041)
DURATION = optical.STAGES[-1][0]
COMPLETE = (1 - 2.**-optical.CAP)**(extended.PERIOD_BOOKINGS * DURATION)
TOL = 2e-8


@cache
def branch(gap, magnitude, orientation, a, b, mode, park, area):
    return program.scatter(gap, magnitude, orientation, a, b, DURATION, mode, park, area)


def detector_law(amplitudes, rails, misses):
    output = np.einsum("roli,hrib->hrolb", amplitudes, rails)
    exits = (abs(output)**2).sum(axis=-1).transpose(0, 2, 1, 3).reshape(len(rails), 12)
    timeout = (1-COMPLETE)*(abs(rails)**2).sum(axis=(1, 2, 3))
    law = np.column_stack((misses, timeout, COMPLETE*exits))
    np.testing.assert_allclose(np.sum(law), 1., atol=TOL, rtol=0)
    return law, output


def joint_labels(orientation, a, b, levels, magnitude):
    photons = (orientation*a, -orientation*b if magnitude else orientation*b)
    labels = []
    for photon, level in zip(photons, levels, strict=True):
        for rung in (-1, 0, 1):
            for line in (-1, 1):
                labels.append({"photon": photon, "rung_in": rung, "rung_out": rung, "line": line,
                               "store_before": levels[0], "store_after": level})
    return labels


def stopped_counts(rng, wave, misses, arrivals):
    rungs = (abs(wave.reshape(len(wave), 3, -1))**2).sum(axis=-1)
    return optical.draw(rng, np.column_stack((misses, arrivals-rungs.sum(axis=1), rungs))).tolist()


def stopped_work(rng, returned, gap, m, park, misses, arrivals, frame, port_index):
    """Use independent stopped copies of the held recoil before terminal rung reads."""
    _, vectors = extended.free_lines(gap, m, park)
    coefficients = returned[:, :, 1, 1, :].copy()
    coefficients[:, 1, :] = 0.
    selected = np.einsum("hrb,rl->hrlb", coefficients, vectors[:, :, 1])*np.sqrt(COMPLETE)
    coin = optical.scatter.rotation(optical.scatter.RUNGS * gap / 4, optical.scatter.X_RAIL)
    after_coin = np.einsum("rjk,hrkb->hrjb", coin, selected)
    np.testing.assert_allclose((abs(selected)**2).sum(axis=(2, 3)),
                               (abs(after_coin)**2).sum(axis=(2, 3)), atol=TOL, rtol=0)
    # The selected native sign and exchanged word carry a factor of 1/2.
    resident = selected[:, :, port_index % 2, :] / (2*np.sqrt(extended.N))
    native = np.einsum("rs,hsb->hrb", frame, resident)
    corrected = np.einsum("rs,hsb->hrb", frame.conj().T, native)
    np.testing.assert_allclose(corrected, resident, atol=TOL, rtol=0)
    return {
        "coin": {name: stopped_counts(rng, wave, misses, arrivals)
                 for name, wave in (("input", selected), ("output", after_coin))},
        "frame": {name: stopped_counts(rng, wave, misses, arrivals)
                  for name, wave in (("input", resident), ("native", native), ("corrected", corrected))},
    }


def independent_clocks(rng, gap, rails, misses, law, magnitude, orientation, a, b, levels, park):
    complete = float(law[:, 2:].sum())
    bright = float(law[:, optical.UPPER].sum())
    _, basis = extended.free_lines(gap, 0, park)
    enrolled = np.einsum("ri,hrib->hrb", basis[[0, 2], :, 1].conj(), rails[:, [0, 2]])
    standing = float(np.vdot(enrolled, enrolled).real)*complete / (1-misses.sum())

    def store_phase(ticks):
        reached = [np.exp(1j*level*program.UNIT*ticks) for level in levels]
        return reached[1]*reached[0].conjugate()

    return {
        "incoming": optical.frequency(rng, lambda t: np.exp(1j*a*program.UNIT*t), complete),
        "outgoing": optical.frequency(rng, lambda t: np.exp(1j*b*program.UNIT*t), bright),
        "standing": optical.material_clock(rng, gap, 0, 1, standing, park, bench=extended),
        "moving": optical.material_clock(rng, gap, orientation*magnitude, 1, bright, park, bench=extended),
        "battery": optical.frequency(rng, store_phase, 1.),
        "echoed_battery": optical.frequency(rng, lambda t: store_phase(t)*store_phase(t).conjugate(), 1.),
    }


def observe(rng, gap, rails, misses, settings, frame, port_index):
    name, magnitude, orientation, a, b = settings
    park = name == "park"
    area = 0. if name == "cut" else 1.
    readout, laws = {}, {}
    for mode in program.MODES:
        amp, eta, levels = branch(gap, magnitude, orientation, a, b, mode, park, area)
        law, returned = detector_law(amp, rails, misses)
        laws[mode] = law
        readout[mode] = optical.draw(rng, law).tolist()
        if mode == "echoed":
            metered = returned
            selected_levels = levels
    np.testing.assert_allclose(laws["bare"], laws["echoed"], atol=TOL, rtol=0)
    result = {"name": name, "magnitude": magnitude, "orientation": orientation, "a": a, "b": b,
              "eta": eta, "readout": readout, "tags": joint_labels(orientation, a, b, selected_levels, magnitude)}
    if name != "cut":
        result["clocks"] = independent_clocks(rng, gap, rails, misses, laws["echoed"], magnitude,
                                              orientation, a, b, selected_levels, park)
        arrivals = (abs(rails)**2).sum(axis=(1, 2, 3))
        result.update(stopped_work(rng, metered, gap, orientation*magnitude, park, misses, arrivals, frame, port_index))
    return result


def launch(rng, gap, rails, misses, prior, frame, port_index):
    settings = [("moving", arm["magnitude"], arm["orientation"], arm["winner"]["a"], arm["winner"]["b"])
                for arm in prior["extended"]]
    fixed = next(arm for arm in settings if arm[1:3] == (2, 1))
    settings.extend((("zero", 0, 1, 512, 512), ("park", 2, 1, program.K, program.K), ("cut", *fixed[1:])))
    return {"arms": [observe(rng, gap, rails, misses, row, frame, port_index) for row in settings]}


def frame_reference(route, seam):
    modes, _ = source.exit_fringe.clock_frame(seam)
    for link in route["links"]:
        if link["kind"] != "gateway":
            continue
        _, turn = source.gateway.endpoint_turns(tuple(link["labels"]), "-")
        if np.linalg.norm(turn - np.eye(3)) > 1e-3:
            return link, modes.conj().T @ turn @ modes, route["cycle"].index(link["ports"][0])
    raise ValueError("The actual archive route has no nontrivial gateway turn")


def run():
    sources = source.open_sources()
    held = sources.pop("donors")
    prior = gzip.decompress((prior_acquisition.HERE/"records.json.gz").read_bytes())
    fixtures = gzip.decompress(prior_acquisition.ROUTES.read_bytes())
    pinned = json.loads(prior)
    assert all(pinned[key] == value for key, value in sources.items())
    assert pinned["route_sha256"] == sha256(fixtures).hexdigest()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    donors = []
    for donor, previous, route in zip(held, pinned["donors"], json.loads(fixtures), strict=True):
        assert previous["source"] == route["source"] == list(donor["source"])
        assert previous["history"] == [list(row) for row in donor["history"]]
        assert previous["cycle"] == route["cycle"]
        frame_link, frame, index = frame_reference(route, donor["seam"])
        stations = [{
            "ruler": optical.ruler(rng),
            "launches": [launch(rng, donor["gap"], rails, misses, p, frame, index)
                         for rails, misses, p in zip(donor["launches"], donor["misses"], station["launches"], strict=True)],
        } for rng, station in zip(rngs, previous["stations"], strict=True)]
        donors.append({"source": previous["source"], "cycle": previous["cycle"], "history": previous["history"],
                       "frame_link": frame_link, "stations": stations})
    return {**sources, "prior_sha256": sha256(prior).hexdigest(), "route_sha256": sha256(fixtures).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "K": program.K, "length": optical.LENGTH, "shots": optical.SHOTS,
            "clock_shots": optical.CLOCK_SHOTS, "family": optical.FAMILY, "duration": DURATION,
            "initial_store": program.K0, "top": program.TOP, "seeds": SEEDS, "donors": donors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the work ledger receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE/"records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "work ledger counts differ from replay"
    print(f"2 archived work ledgers, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
