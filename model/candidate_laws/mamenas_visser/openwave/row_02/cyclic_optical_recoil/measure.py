"""Compare optical recoil with the same accepted cyclic material period."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..gateway_cyclic_clock import measure as cyclic
from ..gateway_optical import source
from . import scatter

HERE = Path(__file__).resolve().parent
SEEDS = (226673, 226699)
SHOTS = 2**24
CLOCK_SHOTS = 2**28
FAMILY = 2**18
CAP = 16
STAGES = ((32, 32), (128, 4), (1024, 1))
LENGTH = scatter.K * scatter.N
UPPER = (9, 13)
TOL = 2e-8


def draw(rng, weights):
    weights = np.asarray(weights)
    assert weights.min() >= -TOL and abs(weights.sum() - 1) <= TOL
    law = weights.clip(0)
    return rng.multinomial(SHOTS, (law / law.sum()).ravel()).reshape(law.shape)


def signed(rng, amplitude, admission, shots):
    values = np.array([amplitude.real, amplitude.imag])
    admitted = rng.binomial(shots, np.clip(admission, 0, 1), size=2)
    plus = rng.binomial(admitted, np.clip((1 + values)/2, 0, 1))
    return np.column_stack((shots - admitted, plus, admitted - plus)).tolist()


def frequency(rng, phase, admission):
    return {"reads": {str(t): signed(rng, phase(t), admission, CLOCK_SHOTS) for t in (1, 16)}}


def optical_winding(rng, winding, admission):
    residue = 0
    records = []
    for bit in range(1, 15):
        denominator = 2**bit
        # The reference uses only previously resolved bits.
        sector = (winding - residue) % denominator
        assert sector in (0, denominator//2)
        admitted = rng.binomial(SHOTS, np.clip(admission, 0, 1))
        plus = rng.binomial(admitted, int(sector == 0))
        assert admitted > 0
        records.append([denominator, residue, SHOTS-admitted, plus, admitted-plus])
        if plus < admitted - plus:
            residue += denominator//2
    decoded = residue - denominator if residue >= denominator//2 else residue
    assert decoded == winding
    return {"winding": decoded, "translation_counts": records}


def material_winding(rng, kick, admission, *, bench=scatter):
    fourier = bench.folded_grating(kick * bench.K)
    overlap = np.vdot(fourier, np.roll(fourier, -1)) / bench.N
    counts = signed(rng, overlap, admission, SHOTS)
    winding = (kick + bench.N//2) % bench.N - bench.N//2
    return {"winding": winding, "quadratures": counts}


def ruler(rng):
    """Read the supplied loop's pulse arrival in the padded-period framework."""
    wave = np.zeros(LENGTH)
    wave[0] = 1.
    records = []
    for direction in (-1, 1):
        for elapsed in (1, 7, 19, LENGTH):
            arrival = np.roll(wave, direction*elapsed)
            counts = rng.multinomial(SHOTS, arrival)
            (receiver,) = np.flatnonzero(counts)
            records.append({"direction": direction, "launch": 0, "receive": int(receiver),
                            "elapsed": elapsed, "counts": int(counts[receiver])})
    return {"loop_steps": LENGTH, "records": records}


@cache
def operator(gap, magnitude, orientation, a, duration, park, area, bench):
    return bench.scatter(gap, magnitude, orientation, a, duration, park=park, area=area)


def laws(gap, rails, misses, magnitude, orientation, incident, duration, park, area=1., *, bench=scatter):
    amplitude, eta = operator(gap, magnitude, orientation, tuple(incident), duration, park, area, bench)
    output = np.einsum("kroli,hrib->khorlb", amplitude, rails, optimize=True)
    exits = (abs(output)**2).sum(axis=-1).reshape(len(incident), len(rails), 12)
    survived = (1 - 2.**-CAP)**(bench.PERIOD_BOOKINGS*duration)
    arrivals = (abs(rails)**2).sum(axis=(1, 2, 3))
    table = np.zeros((len(incident), len(rails), 14))
    table[..., 0] = misses
    table[..., 1] = (1-survived)*arrivals
    table[..., 2:] = survived*exits
    np.testing.assert_allclose(table.sum(axis=(1, 2)), 1., atol=TOL, rtol=0)
    return table, eta


def optical_sweep(rng, gap, rails, misses, magnitude, orientation, park, *, bench=scatter):
    scans = []
    high = scatter.K*magnitude - 1
    winner = None
    for stage, (duration, spacing) in enumerate(STAGES):
        if stage == 0:
            offered = sorted({*range(1, high+1, spacing), high})
        else:
            radius = 2*STAGES[stage-1][1]
            offered = range(max(1, winner-radius), min(high, winner+radius)+1, spacing)
        table, _ = laws(gap, rails, misses, magnitude, orientation, offered, duration, park, bench=bench)
        counts = np.array([draw(rng, row) for row in table.sum(axis=1)])
        completed = counts[:, 2:].sum(axis=1)
        assert np.all(completed > 0)
        winner = offered[np.argmax(counts[:, UPPER].sum(axis=1)/completed)]
        scans.append(np.column_stack((offered, counts)).tolist())
    return winner, scans


def material_clock(rng, gap, winding, line, admission, park, *, bench=scatter):
    period, _, basis = bench.lines_and_basis(gap, winding, park)
    vectors = basis[[0, 2], :, line]

    def phase(ticks):
        turned = np.linalg.matrix_power(period[[0, 2]], ticks)
        read = np.einsum("ri,rij,rj->r", vectors.conj(), turned, vectors)
        np.testing.assert_allclose(read[0], read[1], atol=TOL, rtol=0)
        return read.conj().mean()

    return frequency(rng, phase, admission)


def winning_bank(rng, gap, rails, misses, magnitude, orientation, a, park, *, bench=scatter):
    duration = STAGES[-1][0]
    laws_at_winner, eta = laws(gap, rails, misses, magnitude, orientation, [a], duration, park, bench=bench)
    table = laws_at_winner[0]
    b = scatter.K*magnitude - a
    m = orientation*magnitude
    complete = float(table[:, 2:].sum())
    bright = float(table[:, UPPER].sum())
    _, rest_basis = bench.free_lines(gap, 0, park)
    standing = np.einsum("ril,hrib->hrlb", rest_basis[[0, 2]].conj(), rails[:, [0, 2]])
    populations = (abs(standing)**2).sum(axis=(0, 1, 3))
    factor = complete / (1. - misses.sum())
    return {
        "a": a, "b": b, "eta": eta, "history_counts": draw(rng, table).tolist(),
        "winding": {
            "incoming": optical_winding(rng, orientation*a, complete),
            "outgoing": optical_winding(rng, -orientation*b, bright),
            "initial_material": material_winding(rng, 0, complete, bench=bench),
            "material": material_winding(rng, m, bright, bench=bench),
        },
        "clocks": {
            "incoming": frequency(rng, lambda t: np.exp(1j*a*scatter.UNIT*t), complete),
            "outgoing": frequency(rng, lambda t: np.exp(1j*b*scatter.UNIT*t), bright),
            "standing": material_clock(rng, gap, 0, 1, factor*populations[1], park, bench=bench),
            "standing_minus": material_clock(rng, gap, 0, 0, factor*populations[0], park, bench=bench),
            "moving": material_clock(rng, gap, m, 1, bright, park, bench=bench),
        },
    }


def take_arm(rng, gap, rails, misses, magnitude, orientation, park=False, *, bench=scatter):
    assert (bench.K, bench.UNIT) == (scatter.K, scatter.UNIT)
    winner, scans = optical_sweep(rng, gap, rails, misses, magnitude, orientation, park, bench=bench)
    reads = winning_bank(rng, gap, rails, misses, magnitude, orientation, winner, park, bench=bench)
    return {"magnitude": magnitude, "orientation": orientation, "scans": scans, "winner": reads}


def launch(run_rng, gap, rails, misses):
    active = [take_arm(run_rng, gap, rails, misses, m, sign) for m in (1, 2) for sign in (-1, 1)]
    parked = take_arm(run_rng, gap, rails, misses, 2, 1, park=True)
    cut, _ = laws(gap, rails, misses, 1, 1, [active[1]["winner"]["a"]], STAGES[-1][0], False, area=0.)
    # An independently read grating conversion with the guide held idle.
    far = 1. - float(misses.sum())
    alias = {
        "incoming": optical_winding(run_rng, scatter.K, far),
        "outgoing": optical_winding(run_rng, -2*scatter.K, far),
        "material": material_winding(run_rng, 3, far),
    }
    return {"active": active, "parked": parked, "cut": draw(run_rng, cut[0]).tolist(), "alias": alias}


def run():
    sources = source.open_sources()
    held = sources.pop("donors")
    prior = gzip.decompress((cyclic.HERE/"records.json.gz").read_bytes())
    pinned = json.loads(prior)
    assert all(pinned[key] == value for key, value in sources.items())
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    packets = []
    for donor, row in zip(held, pinned["donors"], strict=True):
        assert row["source"] == list(donor["source"])
        assert row["history"] == [list(event) for event in donor["history"]]
        assert tuple(row["cycle"]) == cyclic.find_cycle(*row["cycle"][:2])
        payload = {key: row[key] for key in ("source", "cycle", "history")}
        payload["stations"] = [{
            "ruler": ruler(rng),
            "launches": [launch(rng, donor["gap"], rails, misses)
                         for rails, misses in zip(donor["launches"], donor["misses"], strict=True)],
        } for rng in rngs]
        packets.append(payload)
    return {**sources, "prior_sha256": sha256(prior).hexdigest(),
            "design_sha256": sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "K": scatter.K, "length": LENGTH, "shots": SHOTS, "clock_shots": CLOCK_SHOTS,
            "cap": CAP, "stages": STAGES, "family": FAMILY, "seeds": SEEDS, "donors": packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the cyclic recoil receipt")
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE/"records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, "cyclic recoil records differ from replay"
    print(f"2 archived cyclic releases, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
