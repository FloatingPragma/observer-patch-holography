"""Compare signed spatial phase on the retained lower-gap arrivals."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log, pi
from pathlib import Path

import numpy as np

from .....row_29.emission_reception.measure import TOL, act, branch, clock
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..retained_optical_arrival.__main__ import OUT as ARRIVAL
from ..retained_optical_arrival.__main__ import apparatus, candidate_routes
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
SEEDS = (390251, 390271)
STARTS = 2**26
FAMILY = 32768
PHASE_SETTINGS = np.array([pi/2, pi/3, -pi/2, -pi/3])
STOPS = ("gateway", "receiver", "sharp_pickup")
ARMS = ("ordinary", "clock_on_first", "clock_on_second")
WORDS = {n: tuple(product((0, 1), repeat=n)) for n in (2, 3)}


def spatial_components(modes, turns):
    ground, lower = modes[:, (0, 1)].T
    cold = np.outer(ground, ground.conj())
    hot = modes[:, 1:] @ modes[:, 1:].conj().T
    launch = np.einsum("a,b,c,d->abcd", lower, ground, ground, ground)
    readings = {stop: [] for stop in STOPS}

    def amplitudes(material, ports):
        values = []
        for port in ports:
            meters = [ground.conj()] * 4
            meters[port] = lower.conj()
            values.append(np.einsum("abcd,a,b,c,d->", material, *meters))
        return np.array(values)

    for sign1, sign2 in WORDS[2]:
        emitted = branch(launch, 0, sign1, turns[0][sign1])
        emitted = act(act(emitted, cold, 0), hot, 1)
        linked = branch(emitted, 1, sign2, turns[1][sign2])
        readings["gateway"].append(amplitudes(linked, (1, 2)))
        for sign3 in (0, 1):
            received = branch(linked, 2, sign3, turns[2][sign3])
            pair = amplitudes(received, (2, 3))
            readings["receiver"].append(pair)
            readings["sharp_pickup"].append([0, pair[1]])

    for stop, expected in zip(STOPS, (1/8, 1/32, 1/64), strict=True):
        values = readings[stop] = np.asarray(readings[stop])
        np.testing.assert_allclose(np.sum(abs(values)**2, axis=1), expected, atol=TOL, rtol=0)
        if stop != "sharp_pickup":
            parity = np.array([1-2*word[-1] for word in WORDS[2 if stop == "gateway" else 3]])
            np.testing.assert_allclose(values[:, 1], parity*values[:, 0], atol=TOL, rtol=0)
    return readings


def reference_phase(modes, levels, turns):
    ground, lower = modes[:, (0, 1)].T
    meter = turns[2][1]
    phase = np.vdot(lower, meter @ lower) * np.vdot(ground, meter @ ground).conj()
    np.testing.assert_allclose(phase, np.exp(1j*levels[1]), atol=TOL, rtol=0)
    return phase


def analyze(values, prep, ratio, rng):
    statements = []
    analyzer = np.exp(-1j*PHASE_SETTINGS)
    weight = np.sum(abs(values)**2, axis=1)
    size = len(weight)
    parity = np.array([1-2*word[-1] for word in WORDS[2 if size == 4 else 3]])
    for arm in ARMS:
        ray = values.copy()
        if arm != "ordinary":
            ray[:, int(arm == "clock_on_second")] *= ratio
        exact = abs(ray[:, [0]] + ray[:, [1]] * analyzer)**2 / 2
        exact = np.clip(exact, 0, weight[:, None])
        categories = np.c_[exact.T, weight - exact.T, np.full(4, 1-weight.sum())]
        # Four independent aperture settings, each offered on all held preparations.
        heralds = rng.binomial(STARTS, prep, size=(4, len(prep)))
        counts = np.array([rng.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), categories, strict=True)])
        hits = counts[:, :size]
        denoms = hits + counts[:, size:2*size]
        p = hits / denoms
        radius = np.sqrt(log(2*FAMILY/.01) / (2*denoms))
        np.testing.assert_array_less(abs(p - exact.T/weight), radius)
        contrasts = (p[:2] - p[2:]) * parity
        errors = radius[:2] + radius[2:]
        standing = (p[1] + p[3] - 1) * parity
        standing_radius = radius[1] + radius[3]
        flat = np.all(values[:, 0] == 0)
        if arm == "ordinary" or flat:
            assert np.all(abs(contrasts) <= errors)
            if not flat:
                assert np.all(standing - standing_radius > .47)
        else:
            direction = -1 if arm == "clock_on_first" else 1
            np.testing.assert_allclose((exact[:, :2] - exact[:, 2:]).T / weight * parity,
                                       np.broadcast_to((direction * ratio.imag * np.sin(PHASE_SETTINGS[:2]))[:, None],
                                                       contrasts.shape), atol=TOL, rtol=0)
            assert np.min(direction*contrasts - errors) > .65
        statements.append({
            "preparation_counts_by_setting_and_opening": heralds.tolist(),
            "bright_dark_by_word_and_other": counts.tolist(),
            "parity_corrected_directional_contrast": contrasts.tolist(),
            "joint_99_contrast_radius": errors.tolist(),
            "parity_corrected_standing_contrast_at_pi_over_three": standing.tolist(),
            "standing_joint_99_radius": standing_radius.tolist(),
        })
    return statements


def run():
    topology, source, *_ = enroll()
    arrival_bytes = ARRIVAL.read_bytes()
    prior = json.loads(gzip.decompress(arrival_bytes))
    starts = tuple(s-1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == prior["held_design_sha256"]
    owners = topology["enrolled_owners"]
    native_routes = candidate_routes(topology)
    routes = [route for link, sites in native_routes for route in ((link, sites), (link, sites[::-1]))]
    instruments = [apparatus(sites) for _, sites in routes]
    preps = []

    def book(**record):
        if record["lag"] != 0:
            return
        saved = prior["held_bookings"][len(preps)]
        assert record["start"] == saved["record_sweep"]
        choices = []
        for i, (link, sites) in enumerate(routes):
            assert record["native"][link] == saved["routes"][i//2]["ordinary_gateway_byte"]
            archived = np.array([record["native_material"][j, port] for j, port in sites])
            modes = instruments[i][0]
            candidates = modes[:3, (1, 0, 0, 0)].T.conj()
            choices.append(float(np.clip(np.prod(abs(np.sum(archived * candidates, axis=1))**2), 0, 1)))
        preps.append(choices)

    checked = replay.run(starts, record_booking=book, topology=topology, source=source)
    assert len(preps) == 16
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    report = []
    for (_, sites), (modes, levels, turns), prep in zip(routes, instruments, np.array(preps).T, strict=True):
        amplitudes = spatial_components(modes, turns)
        ratio = reference_phase(modes, levels, turns)
        phases = []
        for rng in rngs:
            clocks = clock(rng, modes, turns)
            assert all(side[0]["interval"][0] < levels[1] < side[0]["interval"][1] for side in clocks)
            phases.append({
                "source_and_collector_clocks": clocks,
                "panels_by_stop_and_arm": [analyze(amplitudes[stop], prep, ratio, rng) for stop in STOPS],
            })
        report.append({
            "ports": [[owners[i]["row"], p] for i, p in sites],
            "gap": float(levels[1]),
            "prepared_probability_by_opening": prep.tolist(),
            "labs": phases,
        })

    return {
        "retained_arrival_receipt_sha256": sha256(arrival_bytes).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "original_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "original_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_per_setting_and_opening": STARTS,
        "phase_settings": PHASE_SETTINGS.tolist(),
        "stop_order": STOPS, "arm_order": ARMS, "routes": report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    result = (json.dumps(receipt, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(result, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(result))
    print("Signed momentum comparisons on both directions of", len(receipt["routes"])//2, "retained routes")
