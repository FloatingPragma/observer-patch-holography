"""Compare a charged stock with the hole it leaves in a filled reference."""

from collections import deque
from fractions import Fraction
from itertools import permutations, product
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_DOWN, WEAK_UP
from ....electric import CHARGE_THIRDS, DOUBLE, ElectricField, repair_terms, swap_term
from ...row_09.field_source_threshold import closed_loop, optics
from .charge_delivery import FACE, access, verify_delivery_face
from .orbital_charge_phase import source_records
from .staged_echo import CAMERAS, CLOCK, PARTNER, RECEIVER, RIM, SOURCE, graph_for


DONOR_PEER = 1597149957
EXTRA_LOWER = 1597150002
EMPTY_PEER = RIM[1]
SHOTS, SEED = 1 << 19, 2026120387


def prepare_chart(rows, graph):
    """Balance two negative stocks with six separately enrolled colour references."""
    parent = {SOURCE: None}
    pending = deque([SOURCE])
    needed = {PARTNER, DONOR_PEER, EXTRA_LOWER, EMPTY_PEER, *FACE}
    colours = []
    while pending and (not needed <= parent.keys() or len(colours) < 6):
        site = pending.popleft()
        if site not in needed and site != SOURCE and rows[site][8][6] == 1 and len(colours) < 6:
            colours.append(site)
        for peer in sorted(graph[site]):
            if peer not in parent:
                parent[peer] = site
                pending.append(peer)
    assert needed <= parent.keys() and len(colours) == 6
    nodes = {SOURCE}
    for site in [*needed, *colours]:
        while site not in nodes:
            nodes.add(site)
            site = parent[site]
    tree = [(parent[b], b) for b in parent if b in nodes and b != SOURCE]
    rails = [(SOURCE, DONOR_PEER), (RECEIVER, EMPTY_PEER), (EXTRA_LOWER, DONOR_PEER)]
    edges = sorted({tuple(sorted(ab)) for ab in [*tree, *rails, *closed_loop(FACE), (SOURCE, PARTNER)]})
    assert all(b in graph[a] for a, b in edges)
    stocks = dict.fromkeys(nodes, VACANT)
    stocks[SOURCE], stocks[EXTRA_LOWER] = DOUBLE, WEAK_DOWN
    for i, site in enumerate(colours):
        stocks[site] = 1 + i % 3
    subtree = {site: CHARGE_THIRDS[stock] for site, stock in stocks.items()}
    initial = {}
    for a, b in reversed(tree):
        initial[a, b] = -subtree[b]
        subtree[a] += subtree[b]
    assert subtree[SOURCE] == 0
    plain = ElectricField(edges, initial)
    mark = Fraction(-3, 2) - plain.read(SOURCE, RECEIVER)
    orientation = {tuple(sorted((a, b))): 1 if a < b else -1 for a, b in closed_loop(FACE)}
    balanced = {ab: plain.read(*ab) + mark * orientation.get(ab, 0) for ab in edges}
    return edges, stocks, balanced, colours


def port_access(rows, owner, starting_peer, reading_peer):
    mouths = rows[owner][3]
    neighbours = rows[owner][4]
    return access(mouths[neighbours.index(starting_peer)], mouths[neighbours.index(reading_peer)])


def release(rows, graph, coin):
    edges, stocks, balanced, colours = prepare_chart(rows, graph)
    field = ElectricField(edges, balanced, faces=[FACE])
    assert rows[EXTRA_LOWER][8][6] == -3
    def check():
        assert field.divergence() == {a: CHARGE_THIRDS[s] for a, s in stocks.items()}

    def apply(a, b, term):
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        check()

    def exchange(a, b):
        apply(a, b, swap_term(stocks[a], stocks[b], field.read(a, b)))

    def rail_words():
        return [[stocks[a], stocks[b]] for a, b in ((SOURCE, DONOR_PEER), (RECEIVER, EMPTY_PEER))]

    check()
    birth, = (term for term in repair_terms(DOUBLE, VACANT, field.read(SOURCE, PARTNER))
              if term.collar[0] == coin and (term.left, term.right) == (WEAK_DOWN, WEAK_UP))
    apply(SOURCE, PARTNER, birth)
    exchange(EXTRA_LOWER, DONOR_PEER)
    before = rail_words()
    assert before == [[WEAK_DOWN, WEAK_DOWN], [VACANT, VACANT]]
    energy = optics(field, edges, FACE, 0)
    before_flux = field.read(SOURCE, RECEIVER)
    exchange(SOURCE, RECEIVER)
    after_flux = field.read(SOURCE, RECEIVER)
    assert (before_flux, after_flux) == (Fraction(-3, 2), Fraction(3, 2))
    after = rail_words()
    assert after == [[VACANT, WEAK_DOWN], [WEAK_DOWN, VACANT]]
    assert energy == optics(field, edges, FACE, 0)
    exchange(RECEIVER, SOURCE)
    assert rail_words() == before and field.read(SOURCE, RECEIVER) == before_flux
    return {"formation_coin": coin, "six_colour_reference_sites": colours,
            "initial_filled_and_empty_rails": before, "transferred_rail_words": after,
            "charged_receiver_and_donor_hole_relative_thirds": [-3, 3],
            "field_budget_before_and_after": [str(energy)] * 2,
            "transfer_flux_thirds_before_after": [str(before_flux), str(after_flux)]}


def conjugate_guard():
    strict = {(a, b) for a, b in product(range(7), repeat=2) if len(repair_terms(a, b)) > 1}
    assert strict == {(VACANT, DOUBLE), (DOUBLE, VACANT)}
    guard = np.zeros((7, 7, 7, 7), dtype=int)
    for a, b in strict:
        guard[a, b, a, b] = 1
    marginal = np.trace(guard, axis1=1, axis2=3)
    assert np.array_equal(marginal, np.diag([1, 0, 0, 0, 0, 0, 1]))
    good = sum(p[VACANT] == WEAK_DOWN and {(p[a], p[b]) for a, b in strict} == strict
               for p in permutations(range(7)))
    assert good == 0 and CHARGE_THIRDS.count(3) == 0
    return {"tested_stock_permutations": 5040, "preserving_guard_with_vacancy_to_lower": good,
            "partial_trace_of_strict_guard_diagonal": marginal.diagonal().tolist(),
            "local_unitary_scope": "If an independent on-site U on the first factor and V on the "
                                 "second preserve the sharp strict projector, its partial trace must "
                                 "obey U P U-adjoint = P. The vacuum belongs to P; the sharp lower "
                                 "is orthogonal to P. This excludes that sharp image on the full menu."}


def conjugate_study(archive=None):
    source = source_records(archive)
    rows, graph = graph_for(CAMERAS, "face")
    if archive is not None:
        edges, _, _, _ = prepare_chart(rows, graph)
        verify_delivery_face(archive, source["run"], rows, [*edges, *closed_loop(CLOCK)])
    births = [release(rows, graph, coin) for coin in (0, 1)]
    bits = list(product((0, 1), repeat=2))
    swap = np.eye(4)[[bits.index((b, a)) for a, b in bits]]
    flip = np.eye(4)[[bits.index((1 - a, 1 - b)) for a, b in bits]]
    inventory = np.diag([a + b for a, b in bits])
    contrast = np.diag([(a - b)**2 for a, b in bits])
    odd = (np.eye(4) - swap) / 2
    # In the balanced basis |01,E>, |10,E+delta>, the joint stock/link
    # swap interchanges exactly these two columns and its square is I.
    for a, b in bits:
        left, right = (WEAK_DOWN if bit else VACANT for bit in (a, b))
        first = swap_term(left, right, Fraction(-3, 2))
        back = swap_term(first.left, first.right, first.flux)
        assert (back.left, back.right, back.flux) == (left, right, Fraction(-3, 2))
    h = KAPPA * contrast + odd
    assert np.array_equal(flip.T @ h @ flip, h)
    rng = np.random.default_rng(SEED)
    banks = []
    for label, state in (("filled_before", 3), ("empty_before", 0),
                         ("donor_hole_after", 1), ("receiver_particle_after", 2)):
        odd_hits = int(rng.binomial(SHOTS, odd[state, state]))
        banks.append({"setting": label, "contrast_squared": int(contrast[state, state]),
                      "joint_odd_swap_clicks": odd_hits,
                      "contact_mean": KAPPA * contrast[state, state] + odd_hits / SHOTS})
    pair = banks[2]["contact_mean"] + banks[3]["contact_mean"] - banks[0]["contact_mean"] - banks[1]["contact_mean"]
    bound = 2 * sqrt(log(4 / .01) / (2 * SHOTS))
    assert abs(pair - 17) <= bound
    alternatives = []
    times = [0., pi / 6, pi / 4, pi / 2, pi]
    for offset in (0, 4):
        shifted = h + offset * inventory
        diag = shifted.diagonal()
        for t in times:
            u = expm(-1j * t * shifted)
            u0 = expm(-1j * t * h)
            np.testing.assert_allclose(u, np.diag(np.exp(-1j * t * offset * inventory.diagonal())) @ u0,
                                       atol=1e-12, rtol=0)
        p, hole = diag[2] - diag[0], diag[1] - diag[3]
        assert p + hole == 17 and (p, hole) == (8.5 + offset, 8.5 - offset)
        alternatives.append({"offset_per_stock": offset, "contact_on_particle": p, "contact_on_hole": hole,
                             "combined_contact_on": p + hole, "contact_parked_particle": offset,
                             "contact_parked_hole": -offset, "combined_contact_parked": 0})
    return {"source": source, "donor_rail": [SOURCE, DONOR_PEER], "receiver_rail": [RECEIVER, EMPTY_PEER],
            "extra_lower_source": EXTRA_LOWER, "births": births,
            "local_port_swap_access_for_matched_copies": {
                "tag_birth_to_delivery": port_access(rows, SOURCE, PARTNER, RECEIVER),
                "tag_birth_to_donor_meter": port_access(rows, SOURCE, PARTNER, DONOR_PEER),
                "donor_reference_arrival_to_meter": port_access(rows, DONOR_PEER, EXTRA_LOWER, SOURCE),
                "tag_arrival_to_particle_meter": port_access(rows, RECEIVER, SOURCE, EMPTY_PEER)},
            "trials_per_bank": SHOTS, "seed": SEED, "rail_records": banks,
            "inferred_combined_excess": pair, "simultaneous_99pc_pair_halfwidth": bound,
            "occupied_hole_alternatives": alternatives, "five_propagator_exposures": times,
            "guard": conjugate_guard(),
            "scope": "Commissioned filled and empty rails on native enrolled seams. A further sharp lower "
                     "fills the donor reference, six positive electrodes balance the circuit, and local "
                     "full swaps bring stocks to the indicated gateway mouths on matched meter copies. "
                     "The joint odd-swap meter includes the compensating link. A positive charge relative "
                     "to the filled donor is a hole. An emergent collective particle–antiparticle "
                     "symmetry giving independent equality of physical rest energies is a separate premise."}
