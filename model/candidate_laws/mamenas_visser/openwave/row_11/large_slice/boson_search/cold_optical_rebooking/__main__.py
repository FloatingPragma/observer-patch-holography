"""Compare a clocked upstream phase after two native retained rebookings."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from .....row_29.emission_reception.measure import TOL, branch, clock
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..retained_momentum_aperture.__main__ import reference_phase, spatial_components
from ..retained_optical_arrival.__main__ import apparatus, candidate_routes
from ..successive_optical_apertures.__main__ import OUT as PREDECESSOR
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
SEEDS = (390317, 390323)
STARTS = 2**28
FAMILY = 32768
WORDS = tuple(product((0, 1), repeat=4))
RECEIPTS = ("unshifted", "upstream_plus", "upstream_minus", "address_copied", "opposite_order")
CONTACTS = ("collector", "gateway")
LIVE = np.array([word[2:] == (0, 0) for word in WORDS])
PARITY = np.array([1-2*word[1] for word in WORDS])
POOLED_LIVE = np.array([word[2] == 0 for word in WORDS[::2]])
POOLED_PARITY = PARITY[::2]


def native_bookings(modes, turns):
    ground, hot = modes[:, (0, 1)].T
    locations = []
    for site in (1, 2, 3):
        material = [ground] * 4
        material[site] = hot
        locations.append(np.einsum("a,b,c,d->abcd", *material))
    basis = np.asarray(locations).reshape(3, -1)
    bookings = {}
    for site, name in ((2, "collector"), (1, "gateway")):
        for bit in (0, 1):
            full = np.array([branch(ray, site, bit, turns[site][bit]).ravel() for ray in locations])
            reduced = basis.conj() @ full.T
            np.testing.assert_allclose(basis.T @ reduced, full.T, atol=TOL, rtol=0)
            bookings[(name, bit)] = reduced
    return bookings


def cold_map(bookings, chronology):
    word = np.eye(3)
    for booking in chronology:
        word = bookings[booking] @ word
    return word[1:, :2]


def minimal_words(bookings):
    census = []
    successful = []
    for length in range(3):
        for path in product(bookings, repeat=length):
            cold = cold_map(bookings, path)
            singular = np.linalg.svd(cold, compute_uv=False)
            rank = int(np.count_nonzero(singular > TOL))
            census.append({"word": path, "cold_rank": rank, "singular_values": singular.tolist()})
            if rank == 2:
                successful.append(path)
    assert successful == [(("collector", 0), ("gateway", 0))]
    np.testing.assert_allclose(cold_map(bookings, successful[0]), [[.5, .25], [0, .5]], atol=TOL, rtol=0)
    negative = cold_map(bookings, (("collector", 0), ("gateway", 1)))
    np.testing.assert_allclose(negative, [[-.5, .25], [0, 0]], atol=TOL, rtol=0)
    return census


def laws(aperture, bookings, phase, arm):
    readings = np.zeros((2, len(WORDS), 2))
    for k, (emit, gate, third, fourth) in enumerate(WORDS):
        order = CONTACTS[::-1] if arm == "opposite_order" else CONTACTS
        operator = cold_map(bookings, tuple(zip(order, (third, fourth), strict=True)))
        input_ray = aperture[2*emit+gate].copy()
        if arm != "unshifted":
            input_ray[1] *= phase.conjugate() if arm == "upstream_minus" else phase
        if arm == "address_copied":
            rows = (operator*input_ray).T
        else:
            rows = (operator @ input_ray)[None]
        left, right = rows.T
        readings[0, k] = [sum(abs(left-1j*right)**2)/2, sum(abs(left+1j*right)**2)/2]
        readings[1, k] = [sum(abs(left)**2), sum(abs(right)**2)]
    np.testing.assert_allclose(readings[0].sum(axis=1), readings[1].sum(axis=1), atol=TOL, rtol=0)
    return readings


def verify_laws(probabilities, phase):
    quiet, plus, minus, copied, reversed_order = probabilities
    np.testing.assert_allclose(plus[0], minus[0, :, ::-1], atol=TOL, rtol=0)
    np.testing.assert_allclose(plus[1], minus[1], atol=TOL, rtol=0)
    # Forgetting the final gateway sign mixes the live response with the
    # negative branch that lost its pickup component.
    by_suffix = plus[0].reshape(-1, 2, 2).sum(axis=1)
    odd = (by_suffix[:, 0] - by_suffix[:, 1]) / by_suffix.sum(axis=1)
    np.testing.assert_allclose(odd * POOLED_PARITY, (4/7)*phase.imag*POOLED_LIVE, atol=TOL, rtol=0)
    for bank in [quiet, copied, reversed_order]:
        np.testing.assert_allclose(bank[0, :, 0], bank[0, :, 1], atol=TOL, rtol=0)
    np.testing.assert_allclose(plus[0, ~LIVE, 0], plus[0, ~LIVE, 1], atol=TOL, rtol=0)
    assert min(plus[1, LIVE, :].ravel()) > 0


def acquire(probabilities, prepared, lab):
    weights = probabilities.sum(axis=2)
    nominal = np.c_[probabilities.reshape(2, -1), 1-weights.sum(axis=1)]
    heralds = lab.binomial(STARTS, prepared, size=(2, len(prepared)))
    counts = np.array([lab.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), nominal, strict=True)])
    events = counts[:, :-1].reshape(probabilities.shape)[0]
    accepted = events.sum(axis=1)
    local = (events[:, 0] - events[:, 1])/accepted
    radii = np.sqrt(2*log(2*FAMILY/.01)/accepted)
    exact = (probabilities[0, :, 0] - probabilities[0, :, 1])/weights[0]
    np.testing.assert_array_less(abs(local-exact), radii)
    pooled = events.reshape(-1, 2, 2).sum(axis=1)
    pooled_accept = pooled.sum(axis=1)
    pooled_mean = (pooled[:, 0] - pooled[:, 1])/pooled_accept
    pooled_radii = np.sqrt(2*log(2*FAMILY/.01)/pooled_accept)
    return {
        "heralds_by_opening": heralds.tolist(),
        "terminal_Y_and_Z_counts_by_word_and_refusal": counts.tolist(),
        "conditional_Y_by_word": local.tolist(), "simultaneous_99_radius": radii.tolist(),
        "pooled_final_sign_Y_and_radius": [pooled_mean.tolist(), pooled_radii.tolist()],
    }


def read_bounds(observed):
    lower = array_bound(observed[1], positive=1)
    plus_radius = np.array(observed[1]["simultaneous_99_radius"])
    minus_radius = np.array(observed[2]["simultaneous_99_radius"])
    minus = array_bound(observed[2], positive=-1)
    assert min(lower[LIVE].min(), minus[LIVE].min()) > .49
    assert max(lower[~LIVE].max(), minus[~LIVE].max()) <= 0
    rates = np.array(observed[1]["conditional_Y_by_word"])
    reverse = np.array(observed[2]["conditional_Y_by_word"])
    np.testing.assert_array_less(abs(rates+reverse), plus_radius+minus_radius)
    for index in (0, 3, 4):
        row = observed[index]
        assert np.all(abs(np.array(row["conditional_Y_by_word"])) <= row["simultaneous_99_radius"])
    for index, sign in ((1, 1), (2, -1)):
        pooled, radius = observed[index]["pooled_final_sign_Y_and_radius"]
        pooled, radius = np.array(pooled), np.array(radius)
        assert np.all(abs(pooled[~POOLED_LIVE]) <= radius[~POOLED_LIVE])
        assert np.all((sign*POOLED_PARITY*pooled-radius)[POOLED_LIVE] > .42)


def array_bound(observed, positive):
    raw = np.array(observed["conditional_Y_by_word"])
    radius = np.array(observed["simultaneous_99_radius"])
    return positive*PARITY*raw-radius


def run():
    topology, source, *_ = enroll()
    raw = PREDECESSOR.read_bytes()
    predecessor = json.loads(gzip.decompress(raw))
    starts = tuple(s-1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    owners = topology["enrolled_owners"]
    routes = [path for _, sites in candidate_routes(topology) for path in (sites, sites[::-1])]
    instruments = [apparatus(sites) for sites in routes]
    prepared = []

    def at_opening(**record):
        if record["lag"] != 0:
            return
        probabilities = []
        for sites, (modes, _, _) in zip(routes, instruments, strict=True):
            stocks = np.array([record["native_material"][j, p] for j, p in sites])
            refs = modes[:3, (1, 0, 0, 0)].T.conj()
            probabilities.append(float(np.clip(np.prod(abs(np.sum(stocks * refs, axis=1))**2), 0, 1)))
        prepared.append(probabilities)

    replayed = replay.run(starts, record_booking=at_opening, topology=topology, source=source)
    assert len(prepared) == 16
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    routes_report = []
    for i, (sites, (modes, gaps, turns), prep) in enumerate(zip(routes, instruments, np.array(prepared).T, strict=True)):
        addresses = [[owners[j]["row"], p] for j, p in sites]
        assert addresses == predecessor["routes"][i]["route"]
        phase = reference_phase(modes, gaps, turns)
        aperture = spatial_components(modes, turns)["gateway"]
        bookings = native_bookings(modes, turns)
        search = minimal_words(bookings)
        predictions = [laws(aperture, bookings, phase, arm) for arm in RECEIPTS]
        verify_laws(predictions, phase)
        stations = []
        for lab in labs:
            clocks = clock(lab, modes, turns)
            assert all(side[0]["interval"][0] < gaps[1] < side[0]["interval"][1] for side in clocks)
            panels = [acquire(p, prep, lab) for p in predictions]
            read_bounds(panels)
            stations.append({"clock_gaps": clocks, "analyzer_banks_by_arm": panels})
        routes_report.append({
            "ports": addresses,
            "prepared_fractions": prep.tolist(),
            "chronological_cold_rank_census": search,
            "cold_accept_probabilities_by_arm_and_word": [p[0].sum(axis=1).tolist() for p in predictions],
            "stations": stations,
        })
    return {
        "prior_successive_aperture_receipt_sha256": sha256(raw).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archive_sign_bits_checked": replayed["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits_checked": replayed["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_by_opening": STARTS,
        "sign_words": WORDS, "arms": RECEIPTS, "oriented_routes": routes_report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    document = run()
    if args.write:
        raw = (json.dumps(document, separators=(",", ":"), allow_nan=False) + "\n").encode()
        OUT.write_bytes(gzip.compress(raw, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(json.dumps(document)))
    print("Matched cold receivers retain the signed upstream phase on", len(document["oriented_routes"]), "oriented routes")
