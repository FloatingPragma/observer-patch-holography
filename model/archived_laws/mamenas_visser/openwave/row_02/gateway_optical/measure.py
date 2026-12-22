"""Compare a closed optical momentum ledger with a free material clock."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...observer_metrology.mass import optics
from ..charged_phase_transfer import measure as phase
from . import guide, source

HERE = Path(__file__).resolve().parent
SEEDS = (226081, 226099)
INCIDENT = 2**14
MAX_OUT = 3 * INCIDENT
LINES = {"upper": (1, [8, 12]), "lower": (0, [7, 11])}


@cache
def pulse(gap, incident, outgoing, duration, routed, area):
    return guide.scattering(gap, incident, outgoing, duration, routed=routed, area=area)


def laws(gap, rails, misses, incident, offered, duration, routed=True, area=1.):
    amplitudes, eta = pulse(gap, incident, tuple(offered), duration, routed, area)
    exits = np.einsum("kroli,hrib->khorlb", amplitudes, rails, optimize=True)
    clicks = (np.abs(exits)**2).sum(axis=-1).reshape(len(offered), len(rails), 12)
    refusals = np.broadcast_to(misses, clicks.shape[:2])
    table = np.concatenate((refusals[..., None], clicks), axis=-1)
    mass = table.sum(axis=(1, 2))
    np.testing.assert_allclose(mass, 1., atol=2e-8, rtol=0)
    return table / mass[:, None, None], eta


def scan(gap, rails, misses, incident, routed, label, rng):
    grids = []
    _, target = LINES[label]
    winner = None
    for stage, (duration, spacing) in enumerate(optics.STAGES):
        if stage:
            radius = 2 * optics.STAGES[stage - 1][1]
            low, high = max(0, winner - radius), min(MAX_OUT, winner + radius)
        else:
            low, high = 0, MAX_OUT
        offered = range(low, high + 1, spacing)
        table, _ = laws(gap, rails, misses, incident, offered, duration, routed)
        counts = np.array([phase.bank(rng, law, optics.SHOTS) for law in table.sum(axis=1)])
        far = optics.SHOTS - counts[:, 0]
        assert np.all(far > 0)
        winner = offered[np.argmax(counts[:, target].sum(axis=1) / far)]
        grids.append(np.column_stack((offered, counts)).tolist())
    return winner, grids


def material_clock(gap, p, routed, line, admission, rng):
    pair, _, eigenvectors = guide.lines_and_basis(gap, p, routed)
    vectors = eigenvectors[[0, 2], :, line]

    def return_phase(ticks):
        assert ticks % 2 == 0
        held = np.linalg.matrix_power(pair[[0, 2]], ticks // 2)
        means = np.einsum("ri,rij,rj->r", vectors.conj(), held, vectors)
        np.testing.assert_allclose(means[0], means[1], atol=2e-10, rtol=0)
        return means.conj().mean()

    return optics.frequency(return_phase, admission, rng)


def winning_read(gap, rails, misses, incident, winner, routed, label, rng):
    line, target = LINES[label]
    table, eta = laws(gap, rails, misses, incident, [winner], optics.STAGES[-1][0], routed)
    table = table[0]
    counts = phase.bank(rng, table, optics.SHOTS)
    reflected = float(table[:, target].sum())
    assert reflected > 0
    far = 1. - float(misses.sum())
    signed_out = -int(np.sign(incident)) * winner
    material_winding = incident - signed_out
    p = material_winding * optics.FREQUENCY_UNIT
    _, rest_basis = guide.free_lines(gap, 0.)
    standing = np.einsum("ri,hrib->hrb", rest_basis[[0, 2], :, line].conj(), rails[:, [0, 2]])
    standing_fraction = float(np.vdot(standing, standing).real)
    return {
        "winning": winner,
        "eta": eta,
        "history_counts": counts.tolist(),
        "incoming_wavelength": optics.wavelength(incident, far, rng),
        "outgoing_wavelength": optics.wavelength(signed_out, reflected, rng),
        "material_wavelength": optics.wavelength(material_winding, reflected, rng),
        "incoming_clock": optics.frequency(lambda t: optics.optical_step(incident, t).conj(), far, rng),
        "outgoing_clock": optics.frequency(lambda t: optics.optical_step(signed_out, t).conj(), reflected, rng),
        "standing_clock": material_clock(gap, 0., routed, line, standing_fraction, rng),
        "moving_clock": material_clock(gap, p, routed, line, reflected, rng),
    }


def optical_arm(gap, rails, misses, incident, routed, rng):
    scans, lines = {}, {}
    for label in LINES if routed else ("upper",):
        winner, scans[label] = scan(gap, rails, misses, incident, routed, label, rng)
        lines[label] = winning_read(gap, rails, misses, incident, winner, routed, label, rng)
    return {"incident": incident, "scans": scans, "lines": lines}


def acquisition(donor, rails, misses, rng):
    gap = donor["gap"]
    moving = [optical_arm(gap, rails, misses, n, True, rng) for n in (-INCIDENT, INCIDENT)]
    parked = optical_arm(gap, rails, misses, INCIDENT, False, rng)
    cut_setting = moving[-1]["lines"]["upper"]["winning"]
    unlinked, _ = laws(gap, rails, misses, INCIDENT, [cut_setting], optics.STAGES[-1][0], area=0.)
    return {
        "initial_wavelength": optics.wavelength(0, 1. - misses.sum(), rng),
        "moving": moving,
        "parked": parked,
        "cut": phase.bank(rng, unlinked[0], optics.SHOTS).tolist(),
    }


def run():
    lab_streams = [
        [np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(2)]
        for seed in SEEDS
    ]
    speed = [optics.calibrate_speed(rng) for rng, _ in lab_streams]
    sources = source.open_sources()
    donors = sources.pop("donors")
    rows = []
    for donor in donors:
        row = {key: donor[key] for key in ("source", "seam", "history")}
        row["stations"] = [
            [acquisition(donor, rails, missed, rng)
             for rails, missed in zip(donor["launches"], donor["misses"], strict=True)]
            for _, rng in lab_streams
        ]
        rows.append(row)
    return {
        **sources,
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "shots": optics.SHOTS,
        "phase_shots": optics.PHASE_SHOTS,
        "family": optics.BANK_LIMIT,
        "mesh": optics.MESH,
        "length": optics.LENGTH,
        "incidence": INCIDENT,
        "stages": optics.STAGES,
        "seeds": SEEDS,
        "speed_calibrations": speed,
        "donors": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the count receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "saved detector counts differ from replay"
    print(f"2 archived releases, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
