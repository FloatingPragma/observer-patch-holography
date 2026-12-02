"""The witnesses of frame transport: every number its scorecard and overview state.

Each section computes its results from the law of ``law.py``, the turn service of ``turns.py``, the frame
witnesses of ``frames.py`` and the registered witnesses of the evaluation. A residual is checked against the bound 1e-10 and the receipt states the bound.
Other numbers are independent of the basis chosen inside a level and are rounded to six decimals.

    python -m model run --law frame_transport            # recompute and compare with results.json
    python -m model run --law frame_transport --record PATH
"""
from __future__ import annotations

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from collections import deque
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm, null_space
from scipy.optimize import brentq
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.contrast_memory_spherical_v1 import law as registered
from model.candidate_laws.contrast_memory_spherical_v1.common import clean
from model.candidate_laws.interval_echo import candidate as echo
from model.evaluation import evaluate, patch_spatial_readout, repair_band
from model.executable_model import carrier, rotations
from model.experiments.interval_echo_space import instrument as neighbour_instrument
from model.executable_model.carrier import automorphisms

from . import candidate, frames, gateways, law, turns

RECEIPT = Path(__file__).with_name('results.json')
BOUND = 1e-10
PORTS = law.PORTS
DIRECTED = [edge for a, b in carrier.CELL_SEAMS for edge in ((a, b), (b, a))]
WORD_STEPS = tuple(candidate.PARAMETERS['port_turn_service']['value']['word_steps'])
WORD_BOUNDS = {512: 1e-5, 2048: 1e-6}
CENTRAL_WORDS = tuple(product(range(3), range(2), range(6)))


def dev(x):
    x = np.asarray(x)
    return float(np.abs(x).max()) if x.size else 0.0


def r6(x):
    return round(float(x), 6) + 0.0


def bounded(residuals, bound=BOUND):
    """Raise when a residual exceeds its bound; the receipt states the bound."""
    worst = max(residuals, default=0.0)
    if not np.isfinite(worst) or worst > bound:
        raise ArithmeticError(f'a residual of {worst:.3e} exceeds {bound:g}')
    return bound


def exact_zero(value, what):
    if value != 0:
        raise ArithmeticError(f'{what}: {value:.3e} where an exact zero is expected')
    return 0.0


def phases_of(species):
    """The distinct transport phases of a species on the directed seams of the cell."""
    return sorted({law.seam_units(species, a, b) for a, b in DIRECTED})


def half_turns():
    identity = tuple(range(PORTS))
    return [g for g in rotations() if g != identity and all(g[g[p]] == p for p in range(PORTS))]


def registers():
    board = carrier.cell()
    flux = {sum(int(law.UNIT_LINKS[a, b]) for a, b in zip(face, face[1:] + face[:1])) % law.MOD
            for face in law.faces()}
    if flux != {1}:
        raise ArithmeticError('the unit link field does not put one unit of flux through every face')
    return {
        'species': [{'name': s.name, 'port_load': s.load, 'flux_per_face': s.flux, 'occupation': s.rule,
                     'port_states': s.port_states, 'memory_states': s.memory_states,
                     'agreement_energy': s.kappa} for s in law.SPECIES],
        'flux_unit': '2 pi / 20',
        'unit_port_load_flux_per_face': law.LINK_FLUX,
        'faces': len(law.faces()),
        'cell_seams_with_a_link_phase': sum(1 for a, b in board.seams if law.link_units(a, b)),
        'port_register_states': int(np.prod([s.port_states for s in law.SPECIES])),
        'seam_register_states': int(np.prod([s.memory_states for s in law.SPECIES])),
        'one_excitation_registers_on_the_cell': len(candidate.basis(board)),
    }


def interval_echo_identity():
    """With no framed load the law is Interval Echo: generator, registers, rotations and the idle framed seam."""
    board = carrier.cell()
    differences, between = {}, 0
    for key in echo.FEDERATION_LEVELS:
        car = carrier.carrier(key)
        whole = candidate.generator(car).tocoo()
        block = whole.tocsr()[:car.n, :car.n]
        name = carrier.NAMES[key]
        differences[name] = exact_zero(float(abs(block - echo.generator(car)).max()), f'generator on {name}')
        between += int(np.sum((whole.row // car.n != whole.col // car.n) & (whole.data != 0)))
        if candidate.basis(car)[:car.n] != [(*label, 0) for label in echo.basis(car)]:
            raise ArithmeticError('the registers of the registered load differ from Interval Echo')
    turned = max(dev(candidate.represent(g, board)[:PORTS, :PORTS] - echo.represent(g, board)) for g in rotations())
    plain = law.seam(law.REGISTERED, 0, 1)
    h0, h1 = registered.local_term_parts()
    residuals = [dev(plain.W - registered.write()), dev(plain.U - registered.echo()),
                 dev(plain.h - (h0 + law.KAPPA * h1)), dev(plain.reduced() - registered.seam_term(law.KAPPA))]
    idle = 0.0
    for s in law.FRAMED:
        for a, b in DIRECTED:
            q = law.seam(s, a, b)
            n = len(q.loads)
            blank = np.eye(q.dim)[:, 0]
            idle = max(idle, dev(q.h @ blank))
            written = q.U @ blank
            zero = np.r_[np.zeros(n), np.kron([float(contrast == 0) for _, contrast in q.labels],
                                              (np.arange(n) == 0).astype(float))]
            residuals += [abs(np.vdot(written * zero, written).real - 1), dev(q.h @ written),
                          dev(q.U @ written - blank)]
    return {
        'one_load_generator_minus_interval_echo': differences,
        'registers': 'the ports of Interval Echo with species index 0',
        'rotations_minus_interval_echo': exact_zero(turned, 'rotations'),
        'couplings_between_species': between,
        'framed_seam_term_on_empty_ports_with_blank_memory': exact_zero(idle, 'idle framed seam'),
        'largest_residual_below': bounded(residuals),
    }


def seam_law():
    """The seam identities and the clauses of the directed write, on all sixty directed seams of the cell."""
    out = {}
    for s in law.SPECIES:
        residuals, strict, imbalance = [], set(), 0
        for a, b in DIRECTED:
            q, back = law.seam(s, a, b), law.seam(s, b, a)
            n = len(q.loads)
            carried = q.h @ q.J
            residuals += [dev(q.W.conj().T @ q.W - np.eye(n)), dev(q.U - q.U.conj().T),
                          dev(q.U @ q.U - np.eye(q.dim)), dev(q.reversal @ q.W - q.W @ q.T),
                          dev(np.kron(q.D2, np.eye(n)) @ q.W - q.W @ q.C), dev(carried - q.J @ q.reduced()),
                          dev(carried[n:]), dev(sum(k.conj().T @ k for k in q.kraus()) - np.eye(n))]
            total = np.array([x + y for x, y in q.loads], float)
            residuals += [dev(k * (total[:, None] - total[None, :])) for k in q.kraus()]
            for column, (x, y) in enumerate(q.loads):
                for coin in (0, 1):
                    rows = np.array([label * n + r for label, (c, _) in enumerate(q.labels) if c == coin
                                     for r in range(n)])
                    amplitude = q.W[rows, column]
                    residuals.append(abs(np.vdot(amplitude, amplitude).real - 0.5))
                    (first, second), = {q.loads[r % n] for r in rows[np.abs(amplitude) > 1e-12]}
                    imbalance = max(imbalance, abs(first - second))
                    decrease = x * x + y * y - first * first - second * second
                    if 2 * decrease != (x - y) ** 2 - (x + y) % 2:
                        raise ArithmeticError('the write misses the decrease of the squared endpoint loads')
                    if decrease > 0:
                        strict.add((x, y))
            flip = np.zeros((len(q.labels), len(q.labels)))
            for column, (coin, contrast) in enumerate(q.labels):
                flip[q.labels.index((1 - coin, -contrast)), column] = 1
            swap = np.zeros((n, n))
            for column, (x, y) in enumerate(q.loads):
                swap[q.loads.index((y, x)), column] = 1
            residuals.append(dev(np.kron(flip, swap) @ q.W - back.W @ swap))
        entry = {'local_states': q.dim, 'directed_seams': len(DIRECTED), 'link_phases': phases_of(s),
                 'largest_output_imbalance': imbalance, 'strict_inputs': [list(x) for x in sorted(strict)],
                 'largest_residual_below': bounded(residuals)}
        if s.rule == 'exclusion':
            entry['reversal_without_the_exchange_sign_misses_by'] = r6(dev(np.abs(q.reversal) @ q.W - q.W @ q.T))
        out[s.name] = entry
    return out


def harness():
    """The carrier checks of the evaluation on the sector of each species, and the multiplicity check at zero
    agreement energy on the framed loads."""
    board = carrier.cell()
    out = {}
    for s in law.SPECIES:
        checks = evaluate.carrier_checks(candidate.sector(s))
        out[s.name] = {**{key: checks[key]['status'] for key in ('hermitian', 'locality', 'rotations', 'federation',
                                                                'rank_three_response')},
                       'levels': checks['rank_three_response']['detail']}
    free = block_diag(*(law.one_load_generator(board, replace(s, kappa=0.0) if s in law.FRAMED else s).toarray()
                        for s in law.SPECIES))
    check = evaluate.rank_check(free, free, candidate.basis(board))
    out['whole_sector_without_agreement_energy_on_the_framed_loads'] = {
        'rank_three_response': check['status'], 'levels': check['detail']}
    return out


def rotation_products():
    """The sixty rotations on the one-load sector: products of two rotations within and across species."""
    board = carrier.cell()
    labels = candidate.basis(board)
    index = {label: k for k, label in enumerate(labels)}
    actions, bare, residuals = {}, {s.name: 0 for s in law.SPECIES}, []
    for g in rotations():
        turned = candidate.represent(g, board)
        targets = [index[kind, g[p], species] for kind, p, species in labels]
        actions[g] = (targets, turned[targets, np.arange(len(labels))])
        permutation = np.eye(PORTS)[:, np.argsort(g)]
        for s in law.SPECIES:
            cost = law.cell_cost(s)
            bare[s.name] += dev(permutation @ cost - cost @ permutation) < 1e-9
            residuals.append(dev(law.rotation_operator(g, s) @ cost - cost @ law.rotation_operator(g, s)))
    residuals.append(evaluate.rotation_composition_defect(actions, evaluate.species_groups(labels)))
    signs = {s.name: set() for s in law.SPECIES}
    pairs = [(g, h) for g, h in combinations(half_turns(), 2)
             if tuple(g[h[p]] for p in range(PORTS)) == tuple(h[g[p]] for p in range(PORTS))]
    for g, h in pairs:
        for s in law.SPECIES:
            first, second = law.rotation_operator(g, s), law.rotation_operator(h, s)
            ratio = first @ second @ first.conj().T @ second.conj().T
            residuals.append(dev(ratio - ratio[0, 0] * np.eye(PORTS)))
            signs[s.name].add(int(round(ratio[0, 0].real)))
    return {
        'port_permutations_that_commute_with_the_generator_without_port_phases': bare,
        'pairs_of_half_turns_about_perpendicular_axes': len(pairs),
        'sign_between_the_two_orders_of_such_a_pair': {name: sorted(values) for name, values in signs.items()},
        'product_phase_defect_across_all_registers': r6(evaluate.rotation_composition_defect(actions)),
        'largest_residual_below': bounded(residuals),
    }


def band():
    """The registered band witness, the repair half of every species and the intertwiners with L/2."""
    board = carrier.cell()
    half = board.laplacian().toarray() / 2
    slow = (5 - np.sqrt(5)) / 2
    values, vectors = np.linalg.eigh(half)
    frame = vectors[:, np.isclose(values, slow)]
    projector = frame @ frame.T
    whole = repair_band.measure(candidate)
    out = {'registered_witness': {key: whole[key] for key in ('port_to_candidate_map', 'one_load_scalar_offset',
                                                               'lifted_rank')},
           'slow_level': r6(slow)}
    for s in law.SPECIES:
        try:
            repair_band.measure(candidate.sector(s))
            verdict = 'returns'
        except ArithmeticError as error:
            verdict = 'stops: ' + str(error).partition(': ')[2]
        mean, residuals = np.zeros((PORTS, PORTS)), []
        for a, b in board.seams:
            q = law.seam(s, a, b)
            at_a, at_b, empty = (q.loads.index(x) for x in ((1, 0), (0, 1), (0, 0)))
            rest = [p for p in range(PORTS) if p not in (a, b)]
            family = []
            for label in q.kraus():
                k = np.zeros((PORTS, PORTS), complex)
                for port, column in ((a, at_a), (b, at_b)):
                    k[a, port], k[b, port] = label[at_a, column], label[at_b, column]
                k[rest, rest] = label[empty, empty]
                family.append(k)
            residuals.append(dev(sum(k.conj().T @ k for k in family) - np.eye(PORTS)))
            mean += sum(np.abs(k) ** 2 for k in family) - np.eye(PORTS)
        residuals.append(dev(mean + half))
        centered = law.cell_cost(s)
        maps = null_space(np.kron(np.eye(PORTS), centered) - np.kron(half.T, np.eye(PORTS)), rcond=1e-10)
        images = [maps[:, k].reshape(PORTS, PORTS, order='F') @ projector for k in range(maps.shape[1])]
        carrying = int(np.linalg.matrix_rank(np.array([m.ravel() for m in images]), tol=1e-9)) if images else 0
        out[s.name] = {
            'registered_witness_on_this_species': verdict,
            'mean_generator_of_fair_address_writes': '-L/2',
            'intertwiners_with_half_the_laplacian': int(maps.shape[1]),
            'intertwiners_that_carry_the_slow_band': carrying,
            'nearest_level_to_the_slow_level': r6(np.abs(np.linalg.eigvalsh(centered) - slow).min()),
            'largest_residual_below': bounded(residuals),
        }
    return out


def records():
    """Written labels are projectors on the input contrast; the strict write and its reread."""
    out = {}
    for s in law.SPECIES:
        residuals = []
        for units in phases_of(s):
            q = law.seam_at(units, s.rule, s.kappa)
            n = len(q.loads)
            for contrast in sorted({d for _, d in q.labels}):
                read = np.kron(np.diag([float(d == contrast) for _, d in q.labels]), np.eye(n))
                effect = q.W.conj().T @ read @ q.W
                residuals.append(dev(effect - np.diag([float(a - b == contrast) for a, b in q.loads])))
            pair = np.arange(q.dim) % n == q.loads.index((1, 1))
            for loads in [x for x in q.loads if abs(x[0] - x[1]) == 2]:
                column = q.loads.index(loads)
                written = q.U[:, column]
                recovered = q.U @ written
                residuals += [float(np.linalg.norm(written[~pair])),
                              dev(np.abs(recovered) - np.eye(q.dim)[:, column]),
                              dev(q.U @ (q.U @ recovered) - recovered)]
        out[s.name] = {'contrasts_read': sorted({d for _, d in q.labels}),
                       'inputs_of_contrast_two': sum(abs(a - b) == 2 for a, b in q.loads),
                       'largest_residual_below': bounded(residuals)}
    return out


def local_operations():
    """Adaptive branches on one seam are complete and keep the marginal of an entangled disjoint reference."""
    out = {}
    for s in law.SPECIES:
        residuals = []
        for units in phases_of(s):
            q = law.seam_at(units, s.rule, s.kappa)
            n, identity = len(q.loads), np.eye(q.dim, dtype=complex)
            read = [np.diag(np.tile(np.arange(n) == r, q.dim // n)).astype(complex) for r in range(n)]
            maps = [read[t] @ q.U @ (q.U if a < b else identity) @ read[r] @ q.U
                    for r, (a, b) in enumerate(q.loads) for t in range(n)]
            reference = identity / np.sqrt(q.dim)
            after = sum((k @ reference).T @ (k @ reference).conj() for k in maps)
            residuals += [dev(sum(k.conj().T @ k for k in maps) - identity),
                          dev(after - reference.T @ reference.conj())]
        out[s.name] = {'local_states': q.dim, 'adaptive_branches': len(maps), 'seam_phases': len(phases_of(s)),
                       'largest_residual_below': bounded(residuals)}
    return out


def flow():
    """Hermitian generators and their one-parameter groups."""
    board, sphere = carrier.cell(), carrier.federation(0)
    sectors = []
    for s in law.SPECIES:
        sectors += [(f'one {s.name} load, one cell', law.one_load_generator(board, s).toarray()),
                    (f'one {s.name} load, 20 cells', law.one_load_generator(sphere, s).toarray())]
    for s in law.FRAMED:
        sectors += [(f'{count} {s.name} loads, one cell', law.ExclusionSector(s, count).hamiltonian())
                    for count in (2, 3)]
    out, residuals = [], []
    for name, generator in sectors:
        exact_zero(dev(generator - generator.conj().T), f'asymmetry of the generator of {name}')
        levels, vectors = np.linalg.eigh(generator)

        def evolve(t):
            return (vectors * np.exp(-1j * levels * t)) @ vectors.conj().T

        residuals += [dev(evolve(0.37) @ evolve(1.21) - evolve(1.58)),
                      dev(evolve(0.37).conj().T @ evolve(0.37) - np.eye(len(generator)))]
        out.append({'sector': name, 'states': len(generator), 'asymmetry': 0.0})
    return {'sectors': out, 'largest_residual_below': bounded(residuals)}


def public_events():
    """The registered public-event grammar, compiled on the seam of each species."""
    from model.experiments.interval_echo_consensus.public_event_grammar import grammar

    def program(q, refined=False, post=False):
        free = expm(-0.173j * q.h)
        n = len(q.loads)

        def after(a, b):
            if a + b == 0:
                return grammar.Halt('refused:empty')
            end = grammar.Halt('early:unequal' if a != b else 'complete:balanced')
            if post:
                end = grammar.unitary('postrecord echo', q.U, end)
            if a < b:
                end = grammar.unitary('adaptive free contact', free, end)
            if refined:
                end = grammar.coin((Fraction(1, 4), Fraction(3, 4)), lambda _: end, q.dim)
            return end

        read = grammar.Step('sharp material read', tuple(
            (f'material:{a}{b}', np.diag(np.tile(np.arange(n) == j, q.dim // n)).astype(complex), after(a, b))
            for j, (a, b) in enumerate(q.loads)))
        return grammar.unitary('native free contact', free, grammar.unitary('native echo', q.U, read))

    out = {}
    for s in law.SPECIES:
        residuals = []
        for units in phases_of(s):
            q = law.seam_at(units, s.rule, s.kappa)
            rng = np.random.default_rng(8303)
            vectors = rng.normal(size=(q.dim, 7)) + 1j * rng.normal(size=(q.dim, 7))
            rho = vectors @ vectors.conj().T
            rho /= np.trace(rho)
            base, refined, post = (grammar.compile_program(program(q, **options), q.dim)
                                   for options in ({}, {'refined': True}, {'post': True}))
            weights = grammar.runtime_law(base, rho)
            residuals += [dev(grammar.event_effect(base, lambda _: True) - np.eye(q.dim)),
                          abs(sum(weights.values()) - 1)]
            for a, b in q.loads:
                def event(history, label=f'material:{a}{b}'):
                    return label in history

                effect = grammar.event_effect(base, event)
                residuals += [dev(grammar.reconstruct(grammar.probes(effect), q.dim) - effect),
                              dev(effect - grammar.event_effect(refined, event)),
                              dev(effect - grammar.event_effect(post, event)),
                              abs(sum(p for h, p in weights.items() if event(h)) - np.trace(rho @ effect).real)]
        out[s.name] = {'histories': len(base), 'histories_of_the_refinement': len(refined),
                       'probe_coordinates': q.dim ** 2, 'seam_phases': len(phases_of(s)),
                       'largest_residual_below': bounded(residuals)}
    return out


def port_turn_service():
    """The twelve port turns on the five least-cost levels of the framed loads of one cell."""
    board = carrier.cell()
    generators = turns.port_turns()
    anti = [-1j * t for t in generators]
    span = turns.coordinates(turns.independent(anti))
    residuals = []
    for x, y in combinations(anti, 2):
        bracket = turns.coordinates([x @ y - y @ x])[0]
        residuals.append(float(np.linalg.norm(bracket - span.T @ (span @ bracket))))
    brackets = len(residuals)
    for g in rotations():
        u = turns.rotation_on_code(g)
        residuals += [dev(u @ generators[p] @ u.conj().T - generators[g[p]]) for p in range(PORTS)]
        residuals += [float(np.linalg.norm((np.eye(PORTS) - turns.code(s) @ turns.code(s).conj().T)
                                           @ law.rotation_operator(g, s) @ turns.code(s), 2)) for s in law.FRAMED]
    residuals += [abs(np.trace(t)) for t in generators]
    residuals.append(dev(sum(generators) - np.diag([2, 2, 2, -3, -3])))
    form = np.linalg.eigvalsh(np.array([[np.trace(x @ y).real for y in generators] for x in generators]))
    extra = block_diag(turns.own(turns.code(law.A), 0), np.zeros((2, 2)))
    out = {
        'least_cost_levels': {s.name: {'cost': r6(turns.levels(s)[0][0]), 'states': turns.code(s).shape[1]}
                              for s in law.FRAMED},
        'levels_of_one_load': {s.name: [[r6(value), basis.shape[1]] for value, basis in turns.levels(s)]
                               for s in law.SPECIES},
        'twelve_turns': {**turns.describe(generators), 'trace_form': [r6(form[0]), r6(form[-1])],
                         'brackets_checked': brackets, 'rotation_identities_checked': PORTS * len(rotations()),
                         'sum_of_the_twelve': [2, 2, 2, -3, -3],
                         'levels_of_one_turn': [r6(x) for x in np.linalg.eigvalsh(generators[0])]},
        'one_species_alone': {s.name: turns.describe(turns.port_turns((s,))) for s in law.FRAMED},
        'with_the_occupation_of_one_species_at_port_0': turns.describe(generators + [extra]),
    }
    # Bare port occupations with the flow of the cell, and the turn as the weak limit of a bare port phase.
    distance = {p: {p: 0} for p in range(PORTS)}
    for p in range(PORTS):
        todo = [p]
        for q in todo:
            for r in board.neighbours[q]:
                if r not in distance[p]:
                    distance[p][r] = distance[p][q] + 1
                    todo.append(r)
    antipodes = [max(distance[p], key=distance[p].get) for p in range(PORTS)]
    source = (np.eye(PORTS) - np.eye(PORTS)[:, antipodes]) / np.sqrt(2)
    strength, angle = 0.05, 1.0
    out['bare_port_occupations_with_the_flow'] = {}
    out['bare_port_phase_as_a_turn'] = {'strength': strength, 'turn_angle': angle}
    out['interval_echo_source_reaches_levels_of_states'], out['port_reading_after_opposite_turns'] = {}, {}
    for s in law.SPECIES:
        cost = law.cell_cost(s)
        lowest = turns.code(s)
        occupations = [np.diag(e).astype(complex) for e in np.eye(PORTS)]
        out['bare_port_occupations_with_the_flow'][s.name] = turns.describe(occupations + [cost.astype(complex)])
        reached = [basis.shape[1] for _, basis in turns.levels(s)
                   if (np.abs(basis.conj().T @ source) ** 2).sum(axis=0).max() > 1e-9]
        out['interval_echo_source_reaches_levels_of_states'][s.name] = reached
        if s not in law.FRAMED:
            continue
        port = np.zeros((PORTS, PORTS))
        port[0, 0] = 1
        kept = lowest.conj().T @ expm(-1j * angle * (cost + strength * s.load * port) / strength) @ lowest
        ideal = (np.exp(-1j * angle * turns.levels(s)[0][0] / strength)
                 * expm(-1j * angle * s.load * turns.own(lowest, 0)))
        out['bare_port_phase_as_a_turn'][s.name] = {
            'leak_out_of_the_least_cost_level': r6(1 - np.linalg.svd(kept, compute_uv=False).min() ** 2),
            'operator_error_against_the_turn': r6(np.linalg.norm(kept - ideal, 2))}
        start = lowest[1].conj() / np.linalg.norm(lowest[1])
        variations = []
        for p in range(PORTS):
            turn = s.load * turns.own(lowest, p)
            plus, minus = (np.abs(lowest @ (expm(-1j * sign * 0.41 * turn) @ start)) ** 2 for sign in (1, -1))
            variations.append(0.5 * np.abs(plus - minus).sum())
        out['port_reading_after_opposite_turns'][s.name] = {
            'turn_angle': 0.41, 'largest_total_variation': r6(max(variations)),
            'ports_whose_turn_changes_the_reading': sum(1 for v in variations if v > 1e-9)}
    out['largest_residual_below'] = bounded(residuals)
    return out


def central_words():
    """The registered central-word test on the five levels, its records between two cells and the loop phases."""
    generators, axes, coefficients, fit = turns.central_generators()
    three, two = turns.code(law.A), turns.code(law.B)
    identity = np.eye(5)
    residuals = [fit, dev(generators[:, :3, 3:]), dev(generators[:, 3:, :3])]
    angles = (2 * np.pi, 2 * np.pi, np.pi / 3)
    omega = np.exp(2j * np.pi / 3)
    expected = [word for word in CENTRAL_WORDS if (word[0] + word[2]) % 3 == 0 and (word[1] + word[2]) % 2 == 0]
    if expected != sorted({((2 * k) % 3, k % 2, k % 6) for k in range(6)}):
        raise ArithmeticError('the identity words are not the multiples of (2, 1, 1)')
    schedules, words = {}, {}
    for steps in WORD_STEPS:
        base = [turns.ordered_word(generators, c, angle, steps) for c, angle in zip(coefficients, angles)]
        errors = [float(np.linalg.norm(u - expm(1j * angle * g), 2)) for u, angle, g in zip(base, angles, axes)]
        silent = []
        for a, b, c in CENTRAL_WORDS:
            u = np.linalg.matrix_power(base[2], c) @ np.linalg.matrix_power(base[1], b) @ np.linalg.matrix_power(base[0], a)
            errors.append(float(np.linalg.norm(u - block_diag(omega ** (a + c) * np.eye(3), (-1) ** (b + c) * np.eye(2)), 2)))
            if np.linalg.norm(u - identity, 2) < 0.1:
                silent.append((a, b, c))
            words[a, b, c] = u
        if silent != expected:
            raise ArithmeticError(f'the words of {steps} steps resolve other identity words: {silent}')
        half = turns.ordered_word(generators, coefficients[1], np.pi, steps)
        schedules[str(steps)] = {
            'largest_word_error_below': bounded(errors, WORD_BOUNDS[steps]),
            'identity_words': [list(word) for word in silent],
            'weak_half_turn_distance_from_identity': r6(np.linalg.norm(half - identity, 2)),
            'weak_full_turn_distance_from_identity': r6(np.linalg.norm(base[1] - identity, 2))}
    first, second = generators[:, :3, :3], generators[:, 3:, 3:]
    residuals += [abs(np.linalg.det(expm(1j * x * t)) - 1) for t in generators for x in (0.3, 1.7, -2.9)]
    # The weak part on the two levels: three traceless directions normalized to tr(J_i J_k) = delta / 2.
    traceless = turns.independent([-1j * (t - np.trace(t) * np.eye(2) / 2) for t in second])
    gram = np.array([[-np.trace(x @ y).real for y in traceless] for x in traceless])
    weights, mix = np.linalg.eigh(gram)
    spin = [1j * sum(mix[i, k] * traceless[i] for i in range(len(traceless))) / np.sqrt(2 * weights[k])
            for k in range(len(traceless))]
    casimir = sum(j @ j for j in spin)
    residuals.append(dev(casimir - np.diag(np.diag(casimir))))
    squares = {s.name: set() for s in law.FRAMED}
    for g in half_turns():
        for s, basis in ((law.A, three), (law.B, two)):
            u = basis.conj().T @ law.rotation_operator(g, s) @ basis
            size = basis.shape[1]
            for k in range(size):
                unit = u / np.linalg.det(u) ** (1 / size) * np.exp(2j * np.pi * k / size)
                square = unit @ unit
                residuals.append(dev(square - square[0, 0] * np.eye(size)))
                squares[s.name].add(complex(round(square[0, 0].real, 6) + 0.0, round(square[0, 0].imag, 6) + 0.0))
    out = {
        'ranks_on_three_levels_two_levels_and_jointly': [turns.rank(list(first)), turns.rank(list(second)),
                                                         turns.rank(list(generators))],
        'word_labels': ['centre turns of the three levels', 'weak full turns of the two levels',
                        'sixth turns of the common circle'],
        'identity_words_are_the_multiples_of': [2, 1, 1],
        'order_of_the_group_of_identity_words': len(expected),
        'schedules': schedules,
        'weak_casimir_on_the_two_levels': [r6(x) for x in np.diag(casimir).real],
        'common_circle_on_the_three_and_the_two_levels': [2, -3],
        'half_turn_squared': {name: sorted([r6(z.real), r6(z.imag)] for z in values)
                              for name, values in squares.items()},
    }
    # Records: one load shared by two neighbouring cells of the 20-cell federation. The observer of the first
    # cell applies a central word, and every port is read after four waits.
    sphere = carrier.federation(0)
    g1, g2 = sphere.external[0]
    waits = (0.5, 1.0, 2.0, 4.0)
    change = {}
    for s, basis, block in ((law.A, three, slice(0, 3)), (law.B, two, slice(3, 5))):
        levels, vectors = np.linalg.eigh(law.one_load_generator(sphere, s).toarray())
        state = np.zeros(sphere.n, complex)
        for gate in (g1, g2):
            cell_ports = slice(PORTS * (gate // PORTS), PORTS * (gate // PORTS + 1))
            own_state = basis[gate % PORTS].conj() / np.linalg.norm(basis[gate % PORTS])
            state[cell_ports] = basis @ own_state / np.sqrt(2)

        def readings(start):
            return [np.abs((vectors * np.exp(-1j * levels * t)) @ (vectors.conj().T @ start)) ** 2 for t in waits]

        sham = readings(state)
        here = slice(PORTS * (g1 // PORTS), PORTS * (g1 // PORTS + 1))
        for word, u in words.items():
            turned = state.copy()
            turned[here] = (np.eye(PORTS) + basis @ (u[block, block] - np.eye(basis.shape[1])) @ basis.conj().T) @ state[here]
            change[s.name, word] = max(0.5 * np.abs(x - y).sum() for x, y in zip(readings(turned), sham))
    seen = [word for word in CENTRAL_WORDS if max(change['a', word], change['b', word]) >= 1e-3]
    if [word for word in CENTRAL_WORDS if word not in seen] != expected:
        raise ArithmeticError('the words that change no reading are not the identity words')
    out['records_on_a_load_shared_by_two_cells'] = {
        'cells': sphere.cells, 'seam_between_the_two_cells': [int(g1), int(g2)], 'waits': list(waits),
        'words_that_change_a_port_reading': len(seen), 'words': len(CENTRAL_WORDS),
        'smallest_change': r6(min(max(change['a', word], change['b', word]) for word in seen)),
        'total_variation': {name: {label: r6(change[name, word]) for label, word in (
            ('weak_full_turn', (0, 1, 0)), ('centre_turn_of_the_three_levels', (1, 0, 0)),
            ('sixth_turn_of_the_common_circle', (0, 0, 1)), ('generator_of_the_identity_words', (2, 1, 1)))}
            for name in ('a', 'b')}}
    # Loop phases: a loop around m faces of the cell multiplies a load by its flux per face, m times.
    fluxes = {}
    for s in law.FRAMED:
        around = {int(sum(law.seam_units(s, a, b) for a, b in zip(face, face[1:] + face[:1])) % law.MOD)
                  for face in law.faces()}
        fluxes[s.name], = around
    circle = np.diag([2.0, 2, 2, -3, -3])
    elements = []
    for m in range(law.MOD):
        element = block_diag(law.phase(fluxes['a'] * m) * np.eye(3), law.phase(fluxes['b'] * m) * np.eye(2))
        residuals += [dev(element - expm(2j * np.pi * law.LINK_FLUX * m / law.MOD * circle)),
                      abs(np.linalg.det(element) - 1)]
        elements.append((m, law.MOD // gcd(fluxes['a'] * m, law.MOD), law.MOD // gcd(fluxes['b'] * m, law.MOD)))
    residuals.append(dev(block_diag(law.phase(fluxes['a'] * 10) * np.eye(3), law.phase(fluxes['b'] * 10) * np.eye(2))
                         - np.diag([1, 1, 1, -1, -1])))
    out['loop_phases'] = {
        'flux_per_face': fluxes, 'central_elements': len({(fluxes['a'] * m % law.MOD, fluxes['b'] * m % law.MOD)
                                                         for m, _, _ in elements}),
        'faces_whose_loop_is_the_weak_full_turn': 10,
        'orders_of_the_loop_elements': sorted({lcm(a, b) for _, a, b in elements}),
        'loops_with_determinant_one_on_each_block': [m for m, a, b in elements if 3 % a == 0 and 2 % b == 0],
        'loops_that_are_a_centre_turn_of_the_three_levels_alone': [m for m, a, b in elements if a == 3 and b == 1]}
    out['largest_residual_below'] = bounded(residuals)
    return out


def lowest_level(generator, tolerance=1e-8):
    """Energy, states, gap and basis of the lowest level of a Hermitian matrix."""
    levels, vectors = np.linalg.eigh(generator)
    states = int((levels < levels[0] + tolerance).sum())
    return float(levels[0]), states, float(levels[states] - levels[0]), vectors[:, :states]


def matter():
    """What one cell shows toward the matter row, and what it leaves out."""
    board = carrier.cell()
    codes = {s.name: turns.code(s) for s in law.FRAMED}
    five = turns.port_turns()
    residuals = []
    out = {'one_load': {s.name: {
        'states': codes[s.name].shape[1],
        'directions_of_the_traceless_turns': turns.describe(
            [t - np.trace(t) * np.eye(len(t)) / len(t) for t in turns.port_turns((s,))])['closure'],
        'common_circle': s.load} for s in law.FRAMED}}
    # Structure constants of the twelve turns on the five levels: [T_p, T_q] = i sum_r f[p, q, r] T_r.
    rows = turns.coordinates(five).T
    structure = np.zeros((PORTS, PORTS, PORTS))
    for p, q in product(range(PORTS), repeat=2):
        bracket = turns.coordinates([-1j * (five[p] @ five[q] - five[q] @ five[p])])[0]
        structure[p, q] = np.linalg.lstsq(rows, bracket, rcond=None)[0]
        residuals.append(float(np.linalg.norm(rows @ structure[p, q] - bracket)))
    need = {('a', 1): 3, ('a', 2): 3, ('a', 3): 1, ('b', 1): 2, ('b', 2): 1}
    sectors = {(s.name, count): law.ExclusionSector(s, count) for s in law.FRAMED
               for count in range(1, 4) if (s.name, count) in need}
    seams = {tuple(sorted(e)) for e in board.seams}
    triangles = {tuple(sorted(f)) for f in law.faces()}

    def filling(name, count, kappa):
        sector = sectors[name, count]
        species = sector.species
        _, states, gap, basis = lowest_level(sector.hamiltonian(kappa))
        on_level = [species.load * basis.conj().T @ (sector.occupation[:, p][:, None] * basis) for p in range(PORTS)]
        misses = max(dev(-1j * (on_level[p] @ on_level[q] - on_level[q] @ on_level[p])
                         - sum(structure[p, q, k] * on_level[k] for k in range(PORTS)))
                     for p, q in combinations(range(PORTS), 2))
        code = codes[name]
        slater = np.array([[np.linalg.det(code[np.ix_(list(state), list(subset))]) for state in sector.states]
                           for subset in combinations(range(code.shape[1]), count)]).T
        weight = float(np.trace(basis.conj().T @ slater @ slater.conj().T @ basis).real / states)
        together = np.array([tuple(state) in (seams if count == 2 else triangles) for state in sector.states], float)
        return {'states_of_the_lowest_level': states, 'states_of_the_exterior_power': need[name, count],
                'gap_above': r6(gap), 'weight_in_the_exterior_power': r6(abs(weight)),
                'obeys_the_brackets_of_the_twelve_turns': bool(misses < 1e-8),
                **({'read_on_one_seam' if count == 2 else 'read_on_one_face':
                    r6((np.abs(basis) ** 2 * together[:, None]).sum() / states)} if count > 1 else {})}

    out['fillings'] = {}
    for kappa in (law.KAPPA, 0.0):
        table = {key: filling(*key, kappa) for key in need}
        by_states, with_brackets = [], []
        for a_loads, b_loads in product(range(4), range(3)):
            if a_loads == b_loads == 0:
                continue
            parts = [table[name, count] for name, count in (('a', a_loads), ('b', b_loads)) if count]
            if int(np.prod([part['states_of_the_lowest_level'] for part in parts])) == comb(3, a_loads) * comb(2, b_loads):
                by_states.append([a_loads, b_loads])
            if all(part['states_of_the_lowest_level'] == part['states_of_the_exterior_power']
                   and part['obeys_the_brackets_of_the_twelve_turns'] for part in parts):
                with_brackets.append([a_loads, b_loads])
        out['fillings'][f'agreement_energy_{kappa:g}'] = {
            'loads': {f'{count} {name}': row for (name, count), row in table.items()},
            'fillings': 11, 'fillings_with_the_states_of_the_exterior_algebra': len(by_states),
            'fillings_that_also_obey_the_brackets': len(with_brackets), 'those_fillings': with_brackets}
    low, high = 1.0, 1.5
    for _ in range(40):
        middle = (low + high) / 2
        single = lowest_level(sectors['a', 3].hamiltonian(middle))[1] == 1
        low, high = (middle, high) if single else (low, middle)
    out['three_a_loads_have_one_lowest_state_up_to_agreement_energy'] = r6(low)
    # Exchange and the turn through 360 degrees: a half-turn of determinant one, squared.
    g = half_turns()[0]
    out['turn_through_360_degrees'] = {}
    for s in law.FRAMED:
        code = codes[s.name]
        one = code.conj().T @ law.rotation_operator(g, s) @ code
        size = code.shape[1]
        roots = [one / np.linalg.det(one) ** (1 / size) * np.exp(2j * np.pi * k / size) for k in range(size)]
        unit = min(roots, key=lambda x: abs(np.trace(x) - (-1 if size == 3 else 0)))
        sector = sectors[s.name, 2]
        basis = lowest_level(sector.hamiltonian(0.0))[3]
        two = (unit @ one.conj().T)[0, 0] ** 2 * (basis.conj().T @ sector.rotation(g) @ basis)
        residuals += [dev(unit @ unit - (unit @ unit)[0, 0] * np.eye(size)),
                      dev(two @ two - (two @ two)[0, 0] * np.eye(len(two)))]
        out['turn_through_360_degrees'][s.name] = {'one_load': r6((unit @ unit)[0, 0].real),
                                                   'two_loads': r6((two @ two)[0, 0].real),
                                                   'exchange_sign_of_a_filled_seam': -1}
    # Handedness: a reflection of the cell carries the generator to itself only together with conjugation.
    proper = set(rotations())
    reflections = [tuple(int(x) for x in g) for g in automorphisms(board.seams) if tuple(g) not in proper]
    out['handedness'] = {}
    for s in law.FRAMED:
        hop = np.zeros((PORTS, PORTS), complex)
        for a, b in DIRECTED:
            hop[b, a] = law.phase(law.seam_units(s, a, b))
        counts = {'linear': 0, 'with_complex_conjugation': 0}
        for g in reflections:
            for name, target in (('linear', hop), ('with_complex_conjugation', hop.conj())):
                gauge, todo = {0: 1.0 + 0j}, [0]
                for p in todo:
                    for q in board.neighbours[p]:
                        if q not in gauge:
                            gauge[q] = hop[g[q], g[p]] * gauge[p] / target[q, p]
                            todo.append(q)
                counts[name] += all(abs(hop[g[q], g[p]] - gauge[q] * target[q, p] * np.conj(gauge[p])) < 1e-9
                                    for p in range(PORTS) for q in board.neighbours[p])
        out['handedness'][s.name] = {'reflections': len(reflections),
                                     'reflections_that_preserve_the_generator': counts['linear'],
                                     'with_complex_conjugation': counts['with_complex_conjugation']}
    # Transport on the 20-cell federation, the seam between cells as an ordinary seam of the law.
    sphere = carrier.federation(0)
    g1, g2 = sphere.external[0]
    out['transport_between_two_cells_of_the_20_cell_federation'] = {}
    for s in law.FRAMED:
        code = codes[s.name]
        size = code.shape[1]
        generator = law.one_load_generator(sphere, s).toarray() - 6 * s.kappa * np.eye(sphere.n)
        inside = np.kron(np.eye(sphere.cells), code @ code.conj().T)
        first = slice(PORTS * (g1 // PORTS), PORTS * (g1 // PORTS + 1))
        second = slice(PORTS * (g2 // PORTS), PORTS * (g2 // PORTS + 1))
        passed = np.linalg.svd(code.conj().T @ generator[second, first] @ code, compute_uv=False)
        levels, vectors = np.linalg.eigh(generator)
        lowest = vectors[:, :sphere.cells * size]
        leaks = {}
        for wait in (1, 5, 20):
            arrived = ((vectors * np.exp(-1j * levels * wait)) @ vectors.conj().T)[:, first] @ code
            outside = np.linalg.eigvalsh(arrived.conj().T @ (np.eye(sphere.n) - inside) @ arrived)
            leaks[str(wait)] = [r6(outside[0]), r6(outside[-1])]
        out['transport_between_two_cells_of_the_20_cell_federation'][s.name] = {
            'directions_of_the_level': size, 'directions_the_seam_passes': int((passed > 1e-9).sum()),
            'amplitude': r6(passed[0]),
            'coupling_to_higher_levels': r6(np.linalg.norm((np.eye(sphere.n) - inside) @ generator @ inside, 2)),
            'weight_of_the_lowest_levels_of_the_federation_in_the_least_cost_levels':
                r6(np.trace(lowest.conj().T @ inside @ lowest).real / (sphere.cells * size)),
            'read_outside_the_least_cost_levels_after_waits': leaks}
    out['three_state_level_of_the_registered_load'] = r6(turns.levels(law.REGISTERED)[1][0])
    out['largest_residual_below'] = bounded(residuals)
    return out


def oriented_faces(neighbours):
    """The triangles of an inferred neighbour graph, oriented alike across every shared edge."""
    triangles = [t for t in combinations(range(len(neighbours)), 3) if all(neighbours[a, b] for a, b in combinations(t, 2))]
    oriented, todo = {0: triangles[0]}, deque([0])
    while todo:
        a, b, c = oriented[todo.popleft()]
        for x, y in ((a, b), (b, c), (c, a)):
            for j, t in enumerate(triangles):
                if j not in oriented and x in t and y in t:
                    oriented[j] = (y, x, next(v for v in t if v not in (x, y)))
                    todo.append(j)
    if len(oriented) != len(triangles):
        raise ValueError('The inferred triangles do not form one surface')
    return [oriented[j] for j in range(len(triangles))]


def infer_with_flux(calibration, fluxes=range(11)):
    """The registered inverse with one more model parameter: an equal flux through every inferred triangle.

    The reader sees an anonymous table of arrival probabilities. It infers the neighbours as the registered
    inverse does, orients the triangles of that graph, and fits the hop angle for each whole number of twentieths
    of a turn through every triangle. It returns the least such flux whose table reproduces the calibration.
    The fluxes q, −q and 10 ± q give the same sharp tables.
    """
    n = len(calibration)
    off_diagonal = np.sort(calibration[np.triu_indices(n, k=1)])
    gap = np.argmax(np.diff(off_diagonal))
    neighbours = calibration > np.mean(off_diagonal[gap:gap + 2])
    np.fill_diagonal(neighbours, False)
    edges = [(a, b) for a in range(n) for b in range(a + 1, n) if neighbours[a, b]]
    faces = oriented_faces(neighbours)
    curl = np.zeros((len(faces), len(edges)))
    for f, (a, b, c) in enumerate(faces):
        for x, y in ((a, b), (b, c), (c, a)):
            curl[f, edges.index((min(x, y), max(x, y)))] = 1 if x < y else -1
    for flux in fluxes:
        through = np.full(len(faces), 2 * np.pi * flux / 20)
        through[0] -= through.sum()                              # the same flux modulo a whole turn
        link = np.linalg.lstsq(curl, through, rcond=None)[0]
        hops = np.zeros((n, n), complex)
        for (a, b), value in zip(edges, link):
            hops[b, a], hops[a, b] = np.exp(1j * value), np.exp(-1j * value)
        generator = np.diag(neighbours.sum(axis=1)) - hops

        def residual(angle):
            return np.mean(patch_spatial_readout.transitions(generator, angle)[neighbours] - calibration[neighbours])

        if residual(0) * residual(.2) > 0:
            continue
        angle = brentq(residual, 0, .2, xtol=1e-14)
        if np.allclose(patch_spatial_readout.transitions(generator, angle), calibration, rtol=0, atol=1e-10):
            return flux, angle, generator, len(edges)
    raise ValueError('No equal-hop generator with one flux through every triangle reproduces the calibration table')


def local_directions():
    """The registered spatial readout on one sharp load of each species, from anonymous arrival tables."""
    labels = np.random.default_rng(38611).permutation(PORTS)        # the registered relabelling of the ports
    exposure = 1 / 8                                                # the registered exposure
    values, vectors = np.linalg.eigh(carrier.cell().laplacian().toarray())
    slow = vectors[:, np.isclose(values, 5 - np.sqrt(5))]
    gram = 4 * (slow @ slow.T)[np.ix_(labels, labels)]              # Gram matrix of the port directions
    out = {'instrument': 'one sharp load at each port on separate trials, read at its final port; the reader sees '
                         'relabelled arrival probabilities at the registered exposure 1/8 and at twice and three times it',
           'reader': 'model/evaluation/patch_spatial_readout.py'}
    for s in law.SPECIES:
        generator = law.cell_cost(s)

        def record(t):
            table = patch_spatial_readout.transitions(generator, t)
            if not np.allclose(table.sum(axis=0), 1, rtol=0, atol=1e-12):
                raise ArithmeticError('the detector omits an outcome')
            return table[np.ix_(labels, labels)]

        calibration = record(exposure)
        projector, multiplicity = patch_spatial_readout.slow_projector(calibration)
        scale = np.sqrt(projector.diagonal())
        normalized = projector / np.outer(scale, scale)
        residuals = [dev(4 * projector - gram)]
        try:
            angle, laplacian, _, _, _ = patch_spatial_readout.infer(calibration)
            registered_inverse = {'returns': True, 'fitted_edges': int(-np.triu(laplacian, k=1).sum()),
                                  'fitted_hop_angle': r6(angle)}
        except ValueError:
            registered_inverse = {'returns': False,
                                  'largest_difference_to_the_table_of_the_registered_load': float(
                                      f'{np.abs(calibration - patch_spatial_readout.transitions(law.cell_cost(law.REGISTERED), exposure)[np.ix_(labels, labels)]).max():.3g}')}
        flux, angle, model, edges = infer_with_flux(calibration)
        held = []
        for multiplier in (2, 3):
            observed = record(multiplier * exposure)
            independent, held_multiplicity = patch_spatial_readout.slow_projector(observed)
            residuals += [dev(independent - projector),
                          dev(patch_spatial_readout.transitions(model, multiplier * angle) - observed)]
            held.append({'relative_exposure': multiplier, 'independently_read_multiplicity': held_multiplicity})
        out[s.name] = {
            'multiplicity_of_the_slowest_nonconstant_response': multiplicity,
            'best_two_component_relative_gram_error': r6(
                np.linalg.norm(np.linalg.svd(normalized, compute_uv=False)[2:]) / np.linalg.norm(normalized)),
            'registered_equal_hop_inverse': registered_inverse,
            'inverse_with_one_flux_through_every_triangle': {
                'fitted_flux_in_twentieths_of_a_turn': int(flux), 'fitted_edges': edges, 'fitted_hop_angle': r6(angle),
                'held_probabilities_predicted': 2 * PORTS * PORTS},
            'held': held,
            'largest_residual_below': bounded(residuals),
        }
    return out


def neighbour_panels(species, dwells=(2, 4)):
    """The loop of the registered neighbour readout with the one-load generator of one species."""
    names_rng = np.random.default_rng(73109)                        # the registered seeds
    count_rng = np.random.default_rng(92017)
    sites = []
    for level in range(3):
        board = carrier.federation(level)
        generator = candidate.sector(species).generator(board)
        for sender in (0, board.cells // 3, 2 * board.cells // 3):
            neighbours = sorted({b // PORTS for a in range(PORTS * sender, PORTS * (sender + 1))
                                 for b in board.neighbours[a] if b // PORTS != sender})
            if len(neighbours) != 3:
                raise ValueError('Three distinct neighbouring patches required')
            cells = np.array([PORTS * c + names_rng.permutation(PORTS) for c in [sender, *neighbours]])
            launch = np.zeros((board.n, PORTS), dtype=complex)
            launch[cells[0], np.arange(PORTS)] = 1
            home = neighbour_instrument.local_tables(expm_multiply(-1j * generator / 8, launch), cells[:1])[0]
            frame, edges = neighbour_instrument.slow_frame(home[:PORTS])
            site = {'local_rank': frame.shape[1], 'inferred_edges': edges, 'dwells': {}}
            if frame.shape[1] == 3:
                for dwell in dwells:
                    table = neighbour_instrument.local_tables(expm_multiply(-1j * dwell * generator, launch), cells[1:])
                    site['dwells'][str(dwell)] = neighbour_instrument.panel(table, frame, count_rng)[0]
            sites.append(site)
    return sites


def neighbour_directions():
    """The registered neighbour readout on one sharp load of each species, under the seam law of the candidate."""
    stored = json.loads((Path(neighbour_instrument.__file__).with_name('result.json')).read_text(encoding='utf-8'))['sites']
    keys = ('smallest_to_largest', 'rank_two_relative_rms', 'held_decoded_of_eight', 'sham_decoded_of_eight')
    out = {'instrument': 'model/experiments/interval_echo_space/instrument.py with its sender sites, relabellings, '
                         'exposures 2 and 4, gates and 4,194,304 trials per setting; the free evolution uses the '
                         'one-load generator of the species on 20, 80 and 320 cells'}
    for s in law.SPECIES:
        sites = neighbour_panels(s)
        entry = {'sender_sites': len(sites),
                 'sites_with_three_local_components': sum(site['local_rank'] == 3 for site in sites),
                 'inferred_edges': sorted({site['inferred_edges'] for site in sites})}
        for dwell in ('2', '4'):
            panels = [site['dwells'][dwell] for site in sites if dwell in site['dwells']]
            ratio = [panel['smallest_to_largest'] for panel in panels]
            two = [panel['rank_two_relative_rms'] for panel in panels]
            entry[f'exposure_{dwell}'] = {
                'smallest_over_largest_singular_value': [r6(min(ratio)), r6(max(ratio))],
                'two_component_relative_error': [r6(min(two)), r6(max(two))],
                'exact_gates_passed': sum(bool(panel['passes_exact']) for panel in panels),
                'held_words_decoded_from_finite_counts': sum(panel['held_decoded_of_eight'] for panel in panels),
                'held_words': 8 * len(panels),
                'finite_count_gates_passed': sum(bool(panel['passes_sampled']) for panel in panels),
                'single_neighbours_that_resolve_three_components': sum(
                    value >= 0.05 for panel in panels for value in panel['each_recipient_smallest_to_largest']),
                'single_neighbours': sum(len(panel['each_recipient_smallest_to_largest']) for panel in panels)}
        if s is law.REGISTERED:
            entry['equal_to_the_registered_result'] = all(
                round(mine['dwells'][d][k], 9) == round(theirs['dwells'][d][k], 9)
                for mine, theirs in zip(sites, stored) for d in ('2', '4') for k in keys)
        out[s.name] = entry
    return out


SECTIONS = {
    'registers': registers, 'interval_echo_identity': interval_echo_identity, 'seam_law': seam_law,
    'harness_by_species': harness, 'rotation_products': rotation_products, 'band': band, 'records': records,
    'local_operations': local_operations,
    'flow': flow, 'public_events': public_events, 'port_turn_service': port_turn_service,
    'central_words': central_words, 'matter': matter, 'frames': frames.run,
    'gateways': gateways.run, 'local_directions': local_directions, 'neighbour_directions': neighbour_directions,
}


def run():
    return clean({'candidate': candidate.NAME, **{name: section() for name, section in SECTIONS.items()}})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--check', action='store_true', help='compare with results.json (default)')
    parser.add_argument('--record', type=Path, help='write the receipt to a new file')
    args = parser.parse_args(argv)
    result = json.loads(json.dumps(run(), allow_nan=False))
    if args.record:
        with args.record.open('x', encoding='utf-8') as stream:
            stream.write(json.dumps(result, indent=1) + '\n')
        return 0
    stored = json.loads(RECEIPT.read_text(encoding='utf-8'))
    changed = [name for name in result if result[name] != stored.get(name)]
    if changed or set(stored) != set(result):
        raise SystemExit(f'the frame transport receipt differs in {changed or sorted(set(stored) ^ set(result))}')
    turn = result['port_turn_service']['twelve_turns']
    print(f"Frame transport: generator difference to Interval Echo 0 on four carriers; {turn['rank']} independent "
          f"turns close on {turn['closure']} directions; identity words of order "
          f"{result['central_words']['order_of_the_group_of_identity_words']}; one unit of the registered load "
          f"gives {result['frames']['unit_of_registered_load']['twelve_effects']['rank']} of the turn directions.")
    return 0
