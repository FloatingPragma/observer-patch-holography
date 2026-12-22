"""Independent service, propagation and count checks for the source-clock experiment."""
import json
from itertools import pairwise
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from ..clock_readout import angle_read, signed_error
from .experiment import (
    ACTIVE, COMPARISONS, NAMES, SHOTS, SOURCES, clock, federation_routes, first_probability,
    hand, long_polarized, observe, path_read, relay_factor, repeated, routes, service,
)

RECEIPT = Path(__file__).with_name("results.json")


def literal_pair(path, source, sector, medium):
    """Construct the 36-level pair; enumerate the actual eight independent SWAP triples."""
    waiting, effects = clock(path[-2:], sector)
    host = waiting if medium == "polarized" else SOURCES[sector]
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    signs = (np.eye(36) + swap) / 2
    branches = [(SOURCES[source], 1.)]
    for i, edge in enumerate(pairwise(path)):
        target = waiting if i == len(path)-2 else host
        next_branches = []
        for previous, mass in branches:
            plus = [np.trace(signs @ np.kron(a, b)).real
                    for a, b in ((previous, previous), (target, target), (previous, target))]
            for outcomes in np.ndindex(2, 2, 2):
                a, b, ab = (2*k - 1 for k in outcomes)
                bit = int(a + b - 2*ab > 0)
                weight = np.prod([p if k else 1-p for k, p in zip(outcomes, plus)])
                if mass * weight < 1e-15:
                    continue
                joint = law.exchange_control(service(edge, bit), np.kron(previous, target),
                                             float(medium == "idle_exchange" and bit == 0))
                _, receiving = law.marginals(joint)
                next_branches.append((receiving, mass * weight))
        branches = next_branches
    return sum(mass * observe(effects, rho) for rho, mass in branches)


def test_literal_pair_service_and_booking():
    for path in ((0, 1), (0, 1, 8)):
        for medium in NAMES:
            for source in (0, 1, 2):
                assert np.allclose(literal_pair(path, source, 0, medium),
                                   path_read(path, source, 0, medium), rtol=0, atol=2e-13)


def test_transfer_product_and_sensitive_control():
    for path in ((0, 1), (0, 1, 8), (0, 1, 8, 3), (0, 5, 9, 3)):
        for sector in range(2):
            wait, meters = clock(path[-2:], sector)
            full = hand(observe(meters, law.channel(service(path[-2:], 1), wait)))
            gamma = np.angle(full)
            for medium in NAMES:
                like, opposite = (hand(path_read(path, q, sector, medium)) for q in (sector, 1-sector))
                d = (opposite.imag - like.imag) / full.imag
                factors = [relay_factor(wait, e) for e in list(pairwise(path))[:-1]]
                if medium == "stationary":
                    expected = float(len(path) == 2) / 6
                elif medium == "idle_exchange":
                    expected = (5/9)**(len(path)-2) / 6
                else:
                    assert all(0 <= v <= np.sin(gamma)**2/2 + 1e-14 for v in factors)
                    expected = np.prod(factors) / 6
                    _, relay_banks = long_polarized(path, sector)
                    assert np.allclose(relay_banks[sector], path_read(path, sector, sector, medium),
                                       rtol=0, atol=2e-14)
                assert abs(d - expected) < 2e-14


def test_repeated_clock_and_static_invariance():
    # Arbitrary real contrast across every pair of port labels, including gateways
    # from the registered formation experiment's common frame.
    generators = law.generators(*law.port_vectors())
    for i, g in enumerate(generators):
        for h in generators[i:]:
            for s in (0., np.sqrt(2/3), ACTIVE):
                ops = law.kraus(law.seam_unitary(law.seam_terms(g, h), s))
                for stock in SOURCES:
                    assert np.allclose(law.channel(ops, stock), stock, rtol=0, atol=2e-15)
    for sector in range(2):
        edge = (8, 3)
        wait, meters = clock(edge, sector)
        full = hand(observe(meters, law.channel(service(edge, 1), wait)))
        for source in range(3):
            for far in (False, True):
                p = first_probability(sector if far else source, sector)
                for n in (1, 3, 7):
                    assert abs(hand(repeated(edge, sector, source, far, n)) - (1 - p + p*full)**n) < 2e-14


def test_route_enrollment_and_count_decoding():
    record = json.loads(RECEIPT.read_text())
    all_routes = routes()
    assert [len(batch) for batch in all_routes] == [60, 120, 120]
    for batch in all_routes:
        assert {route[0] for route in batch} == set(range(12))
    for level, (cells, path) in enumerate(federation_routes().items()):
        board = federation(level)
        assert board.cells == cells
        assert all(y in board.neighbours[x] for x, y in pairwise(path))
        assert path[-1] // 12 == path[-2] // 12
    for lab in record["labs"]:
        assert lab["source_sector_counts"]["0"]["draws"] == [SHOTS, 0]
        assert lab["source_sector_counts"]["1"]["draws"] == [0, SHOTS]
        for key, raw in lab["shell_source_banks"].items():
            medium, tail = key.split("/")
            t = int(tail[-1])
            for r, banks in enumerate(raw):
                observed = lab["shell_reads"][key]["shells"][r]
                for bank in banks:
                    assert all(sum(bank[axis]["draws"]) == SHOTS for axis in ("X", "Y"))
                oppos, like = (angle_read(banks[q], COMPARISONS) for q in (1-t, t))
                assert np.allclose(observed["phase_difference_rad"],
                                   [oppos[0]-like[1], oppos[1]-like[0]], rtol=0, atol=1e-12)
                diff = observed["normalized_y_difference"]
                if medium == "stationary" or r == 0:
                    expected = float(r == 0) / 6
                    assert diff[0] <= expected <= diff[1]
                if medium == "idle_exchange":
                    assert diff[0] <= (5/9)**r/6 <= diff[1]
            if medium != "idle_exchange":
                assert not any(v["covered"] for v in lab["shell_reads"][key]["two_shell_fit"].values())
            else:
                assert not any(v["nonzero_amplitude_resolved"]
                               for v in lab["shell_reads"][key]["two_shell_fit"].values())
        for value in lab["federation_clock_at_seven_visits"].values():
            lo, hi = value["phase_difference_rad"]
            assert lo <= 0 <= hi
        for value in lab["federation_aligned_frame_single_polarized_pass"].values():
            gains = value["ordered_relay_factors"]
            predicted = float(value["theoretical_difference_normalized_y"])
            assert 0 <= predicted <= (0.5**len(gains))/6
        for medium in NAMES:
            audit = lab["representative_audit"][medium]
            theory = record["representative_conditionals"][medium]
            for word, bank in audit["conditional_swap_counts"].items():
                reflected = np.asarray(bank["draws"])/SHOTS
                assert np.max(np.abs(reflected-theory["conditional_swap_triples"][word])) < signed_error(SHOTS, COMPARISONS)
            for bank in audit["word_by_outcome"].values():
                assert np.asarray(bank["draws"]).sum() == SHOTS
        for check in lab["externally_written_one_eighth_over_radius"].values():
            assert check["fit"]["nonzero_held_match"]
            for shell in check["shells"]:
                lo, hi = shell["phase_difference_rad"]
                assert lo <= 1/(8*shell["radius"]) <= hi
