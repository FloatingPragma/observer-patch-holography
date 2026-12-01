"""The registered loads turn the frames: exact witnesses on one cell.

A unit of the registered load at a port gives a unit port load one twelfth of a turn around that port
(``law.load_links``). The witnesses use a cell that holds twelve units of the registered load, with the loads
0, 1 and 2 of Interval Echo on its ports, and one framed load.

- ``settled_cell``: one unit per port gives the registered link table and the two fluxes of the framed loads.
- ``placements``: every placement of the twelve units and the least-cost levels of a framed load on it.
- ``unit_of_registered_load``: what one unit at a port does to those levels, against the turn of that port.
- ``port_service``: one unit moved to another port and back as a weak operation, read in port records.
- ``rechartings``: histories of such moves after which a framed load is read as on the rotated cell.
- ``repair``: the registered seam event returns the cell to one unit per port, and the turns close there.

Every number is derivation and audit on the operators of the law. The port records named in each section are
what an observer of the cell reads.
"""
from __future__ import annotations

from collections import deque
from itertools import combinations, product

import numpy as np

from model.candidate_laws.contrast_memory_spherical_v1 import law as registered
from model.executable_model import CELL_SEAMS, cell, rotations

from . import law, turns

PORTS = law.PORTS
BOUND = 1e-10
MOVES = [(p, r) for p in range(PORTS) for r in range(PORTS) if p != r]          # one unit from port r to port p
SOURCE = np.array([a for a, _ in CELL_SEAMS])
TARGET = np.array([b for _, b in CELL_SEAMS])
EXPOSURES = (5.0, 10.0, 20.0, 40.0)
ORDER_SEED = 20261201
WAIT_SEED = 7

# Histories found by a numerical search over sixteen moves and their exposures. Each move takes one unit of the
# registered load from a port to another port, holds it for the exposure and takes it back.
HISTORIES = {
    'by 72 degrees about a port': (
        (0, 5, 6, 3, 2, 11, 8, 1, 9, 4, 7, 10),
        ((7, 1, 0.08), (6, 9, 15.83), (11, 5, 18.11), (2, 7, 43.71), (6, 8, 0.26), (10, 5, 10.26), (9, 1, 46.57),
         (9, 4, 33.27), (1, 11, 0.15), (7, 6, 24.65), (10, 0, 23.07), (5, 6, 31.48), (7, 1, 13.02))),
    'by 120 degrees about a face': (
        (1, 5, 6, 2, 10, 0, 3, 9, 4, 11, 8, 7),
        ((6, 8, 25.05), (5, 7, 0.09), (3, 11, 19.38), (7, 11, 9.90), (9, 5, 25.36), (8, 7, 35.33), (0, 3, 19.07),
         (5, 11, 15.95), (7, 4, 9.38), (0, 11, 25.06), (8, 6, 9.41), (9, 10, 0.22), (7, 8, 6.43), (5, 10, 9.95),
         (5, 10, 9.94))),
    'by 180 degrees about a seam': (
        (1, 0, 3, 2, 6, 7, 4, 5, 11, 10, 9, 8),
        ((7, 6, 6.39), (5, 3, 19.20), (0, 7, 22.01), (1, 7, 28.32), (2, 1, 18.82), (6, 9, 10.18), (3, 7, 0.17),
         (9, 2, 15.71), (2, 3, 24.89), (3, 8, 0.18), (4, 11, 3.09), (3, 2, 25.26))),
}


def dev(x):
    x = np.asarray(x)
    return float(np.abs(x).max()) if x.size else 0.0


def r6(x):
    return round(float(x), 6) + 0.0


def bounded(residuals, bound=BOUND):
    worst = max(residuals, default=0.0)
    if not np.isfinite(worst) or worst > bound:
        raise ArithmeticError(f'a residual of {worst:.3e} exceeds {bound:g}')
    return bound


def distances():
    """Seam distance between the ports of the cell."""
    board = cell()
    table = np.zeros((PORTS, PORTS), dtype=int)
    for start in range(PORTS):
        seen, todo = {start: 0}, deque([start])
        while todo:
            p = todo.popleft()
            for q in board.neighbours[p]:
                if int(q) not in seen:
                    seen[int(q)] = seen[p] + 1
                    todo.append(int(q))
        table[start] = [seen[p] for p in range(PORTS)]
    return table


def moved(to, source):
    """Registered loads of the cell with one unit taken from ``source`` to ``to``."""
    loads = np.ones(PORTS)
    loads[to] += 1
    loads[source] -= 1
    return loads


def costs(species, loads):
    """Seam costs of one framed load for a batch of placements of twelve units (rows of ``loads``)."""
    loads = np.atleast_2d(np.asarray(loads, float))
    hop = 5 * np.eye(PORTS) - 2 * law.cell_cost(species)
    turn = np.exp(2j * np.pi * species.load * ((loads - 1.0) @ law._load_kernel().T) / 60)
    A = np.broadcast_to(hop, (len(loads), PORTS, PORTS)).copy()
    A[:, TARGET, SOURCE] *= turn
    A[:, SOURCE, TARGET] *= np.conj(turn)
    return (5 * np.eye(PORTS) - A) / 2


def evolve(generator, time):
    values, vectors = np.linalg.eigh(generator)
    return (vectors * np.exp(-1j * values * time)) @ vectors.conj().T


def own_state(species, port):
    """The state of the least-cost level that belongs to one port, on the twelve ports."""
    basis = turns.code(species)
    vector = basis @ basis[port].conj()
    return vector / np.linalg.norm(vector)


def variation(p, q):
    return 0.5 * float(np.abs(p - q).sum())


def code_generator(species, loads):
    """The split least-cost level of a placement, carried back to the settled level by the closest unitary."""
    values, vectors = np.linalg.eigh(law.framed_cell_cost(species, loads))
    d = turns.code(species).shape[1]
    u, _, vh = np.linalg.svd(turns.code(species).conj().T @ vectors[:, :d])
    q = u @ vh
    return q @ np.diag(values[:d]) @ q.conj().T


def responses(loads):
    """Port turns on the lowest three and two states of a placement: the part its flow leaves constant."""
    blocks = []
    for species in law.FRAMED:
        values, vectors = np.linalg.eigh(law.framed_cell_cost(species, loads))
        d = turns.code(species).shape[1]
        low = vectors[:, :d]
        cuts = [0, *(np.flatnonzero(np.diff(values[:d]) > 1e-9) + 1), d]
        level = [low[:, i:j] for i, j in zip(cuts, cuts[1:])]
        blocks.append([species.load * low.conj().T @ sum(
            g @ np.outer(g[port].conj(), g[port]) @ g.conj().T for g in level) @ low for port in range(PORTS)])
    joint = []
    for a, b in zip(*blocks):
        m = np.zeros((5, 5), complex)
        m[:3, :3], m[3:, 3:] = a, b
        joint.append(m)
    report = turns.describe(joint)
    return report['rank'], report['closure']


# ------------------------------------------------------------------------------------------------ sections
def settled_cell():
    links = law.load_links()
    around = {int(round(sum(links[a, b] for a, b in zip(face, face[1:] + face[:1])))) % 60 for face in law.faces()}
    if around != {3}:
        raise ArithmeticError('one unit per port does not put three units of 2 pi / 60 through every face')
    residuals = [dev(law.framed_cell_cost(s) - law.cell_cost(s)) for s in law.FRAMED]
    single = {s.name: 12 // int(np.gcd(12, abs(s.load))) for s in law.FRAMED}
    return {
        'turn_of_a_unit_port_load_round_one_unit_of_the_registered_load': '1/12 of a turn, one sixtieth through '
                                                                          'each of the five faces at its port',
        'units_of_2_pi_over_60_through_every_face': 3,
        'turns_round_the_whole_cell_for_a_unit_port_load': 1,
        'flux_per_face_in_units_of_2_pi_over_20': {
            s.name: {'from_the_registered_loads': s.load % law.MOD, 'sign_of_an_odd_port_load': 10 * (s.load % 2),
                     'seen': (s.load + 10 * (s.load % 2)) % law.MOD, 'species_flux': s.flux} for s in law.FRAMED},
        'totals_with_single_valued_frames_are_multiples_of': {**single, 'both': int(np.lcm.reduce(list(single.values())))},
        'cost_minus_the_registered_cell_cost_below': bounded(residuals, 1e-12),
    }


def placements():
    grid = np.array(list(product(range(3), repeat=PORTS)), dtype=np.int8)
    grid = grid[grid.sum(axis=1) == PORTS]
    mismatch = ((grid.astype(int) - 1) ** 2).sum(axis=1)
    opposite = np.argmax(distances() == 3, axis=1)
    symmetric = np.all(grid == grid[:, opposite], axis=1)
    out = {'placements_of_twelve_units_with_loads_0_1_2': int(len(grid)), 'equal_on_opposite_ports': int(symmetric.sum())}
    spread = {}
    for species in law.FRAMED:
        d = turns.code(species).shape[1]
        low = np.vstack([np.linalg.eigvalsh(costs(species, grid[i:i + 20000]))[:, :d] for i in range(0, len(grid), 20000)])
        spread[species.name] = low[:, -1] - low[:, 0]
        intact = spread[species.name] < 1e-9
        out[species.name] = {
            'placements_with_one_least_cost_level': int(intact.sum()),
            'of_them_equal_on_opposite_ports': int((intact & symmetric).sum()),
            'of_them_at_the_cost_of_the_settled_cell': int((intact & (np.abs(low[:, 0] - turns.levels(species)[0][0]) < 1e-9)).sum()),
            'least_cost_from': r6(low[:, 0].min()), 'least_cost_to': r6(low[:, 0].max())}
    out['spread_of_the_least_cost_levels_by_mismatch'] = {
        str(int(m)): {'placements': int((mismatch == m).sum()),
                      **{name: [r6(values[mismatch == m].min()), r6(values[mismatch == m].mean()),
                                r6(values[mismatch == m].max())] for name, values in spread.items()}}
        for m in sorted(set(mismatch.tolist()))}
    return out


def unit_of_registered_load():
    adjacency = np.zeros((PORTS, PORTS))
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    values, vectors = np.linalg.eigh(adjacency)
    bands = {name: (lambda v: v @ v.T)(vectors[:, np.abs(values - value) < 1e-9])
             for name, value in (('3', 5 ** 0.5), ('5', -1.0), ("3'", -(5 ** 0.5)))}
    residuals, weights, effects = [], {}, {}
    for species in law.FRAMED:
        basis = turns.code(species)
        hop = 5 * np.eye(PORTS) - 2 * law.cell_cost(species)
        effect, turn = [], []
        for port in range(PORTS):
            deviation = -np.ones(PORTS) / PORTS
            deviation[port] += 1
            units = law._load_kernel() @ deviation
            change = np.zeros((PORTS, PORTS), complex)
            for (a, b), unit in zip(CELL_SEAMS, units):
                change[b, a] = hop[b, a] * (2j * np.pi * species.load * unit / 60)
                change[a, b] = np.conj(change[b, a])
            effect.append(basis.conj().T @ (-change / 2) @ basis)
            turn.append(species.load * turns.own(basis, port))
        effect, turn = np.array(effect), np.array(turn)
        turn = turn - turn.mean(axis=0)
        residuals += [dev(np.trace(effect, axis1=1, axis2=2)), dev(effect.sum(axis=0))]
        weights[species.name] = {}
        for name, projector in bands.items():
            e = np.einsum('pr,rij->pij', projector, effect)
            t = np.einsum('pr,rij->pij', projector, turn)
            if np.linalg.norm(t) < 1e-9:
                residuals.append(float(np.linalg.norm(e)))
                weights[species.name][name] = 0.0
                continue
            alpha = np.vdot(t, e) / np.vdot(t, t)
            residuals += [abs(alpha.imag), float(np.linalg.norm(e - alpha * t))]
            weights[species.name][name] = r6(alpha.real)
        effects[species.name] = effect
    joint = []
    for a, b in zip(effects['a'], effects['b']):
        m = np.zeros((5, 5), complex)
        m[:3, :3], m[3:, 3:] = a, b
        joint.append(m)
    form = np.linalg.eigvalsh(np.array([[np.trace(x @ y).real for y in joint] for x in joint]))
    turned = max(dev(u @ joint[p] @ u.conj().T - joint[g[p]])
                 for g in rotations() for u in [turns.rotation_on_code(g)] for p in range(PORTS))
    centred = [t - sum(turns.port_turns()) / PORTS for t in turns.port_turns()]
    return {
        'effect_of_one_unit_at_a_port_as_a_multiple_of_the_turn_of_that_port': weights,
        'bands_of_port_deviations': "3 and 5 act on the three levels, 3' on the two levels",
        'twelve_effects': turns.describe(joint),
        'trace_form': {'positive_directions': int((form > 1e-9).sum()), 'least_positive': r6(form[form > 1e-9].min())},
        'directions_shared_with_the_centred_port_turns': turns.rank([-1j * m for m in joint + centred]),
        'rotations_carry_the_effect_at_port_p_to_port_r_p_below': bounded([turned], 1e-12),
        'largest_residual_below': bounded(residuals),
    }


def port_service():
    far = distances()
    grid = np.linspace(0, 400, 4001)
    out = {'history': 'one unit of the registered load is taken from a port to another port, held for an exposure '
                      'and taken back; the framed load starts in the state of the least-cost level of one port '
                      'and is read at a port'}
    weak, seen, generators = {}, {}, {}
    for species in law.FRAMED:
        basis = turns.code(species)
        spacing = turns.levels(species)[1][0] - turns.levels(species)[0][0]
        weak[species.name] = {'spacing_above_the_least_cost_level': r6(spacing)}
        for d in (1, 2, 3):
            to, source = next(move for move in MOVES if far[move] == d)
            values, vectors = np.linalg.eigh(law.framed_cell_cost(species, moved(to, source)))
            start = vectors.conj().T @ basis
            leak = 0.0
            for time in grid:
                # the least probability of staying, over every state of the level: the least singular value squared
                kept = np.linalg.svd(start.conj().T @ (np.exp(-1j * values * time)[:, None] * start), compute_uv=False)
                leak = max(leak, 1 - float(kept.min()) ** 2)
            weak[species.name][f'seam_distance_{d}'] = {
                'split': r6(values[basis.shape[1] - 1] - values[0]),
                'largest_probability_outside_the_least_cost_level': r6(leak)}
        moves = [evolve_parts(law.framed_cell_cost(species, moved(*move))) for move in MOVES]
        seen[species.name] = {}
        for exposure in EXPOSURES:
            best = 0.0
            for values, vectors in moves:
                for port in range(PORTS):
                    psi = own_state(species, port)
                    after = vectors @ (np.exp(-1j * values * exposure) * (vectors.conj().T @ psi))
                    best = max(best, variation(np.abs(after) ** 2, np.abs(psi) ** 2))
            seen[species.name][f'exposure_{exposure:g}'] = r6(best)
        generators[species.name] = [code_generator(species, moved(*move)) for move in MOVES]
    out['weak_against_the_level_spacing'] = weak
    out['largest_change_of_the_port_record'] = seen
    traceless = {name: [g - np.trace(g) / len(g) * np.eye(len(g)) for g in gens] for name, gens in generators.items()}
    joint = []
    for a, b in zip(traceless['a'], traceless['b']):
        m = np.zeros((5, 5), complex)
        m[:3, :3], m[3:, 3:] = a, b
        joint.append(m)
    out['directions_on_the_least_cost_levels'] = {
        'moves': len(MOVES), **{name: turns.describe(gens) for name, gens in traceless.items()},
        'both': turns.describe(joint)}
    rng = np.random.default_rng(ORDER_SEED)
    waits = rng.uniform(0, 200, 64)
    order = {}
    for species in law.FRAMED:
        basis = turns.code(species)
        free = [evolve(law.cell_cost(species), wait) for wait in waits]

        def record(state):
            return np.mean([np.abs(f @ state) ** 2 for f in free], axis=0)

        rows = []
        for _ in range(400):
            first, second = rng.choice(len(MOVES), 2, replace=False)
            t1, t2 = rng.uniform(8, 40, 2)
            port = int(rng.integers(PORTS))
            u1 = evolve(law.framed_cell_cost(species, moved(*MOVES[first])), t1)
            u2 = evolve(law.framed_cell_cost(species, moved(*MOVES[second])), t2)
            psi = own_state(species, port)
            ab, ba = record(u2 @ u1 @ psi), record(u1 @ u2 @ psi)
            c1, c2 = evolve(generators[species.name][first], t1), evolve(generators[species.name][second], t2)
            phi = basis.conj().T @ psi
            mab, mba = np.abs(basis @ (c2 @ c1 @ phi)) ** 2, np.abs(basis @ (c1 @ c2 @ phi)) ** 2
            rows.append((variation(ab, ba), max(variation(ab, mab), variation(ba, mba))))
        rows = np.array(rows)
        same = evolve(law.framed_cell_cost(species, moved(*MOVES[0])), 20.0)
        again = evolve(law.framed_cell_cost(species, moved(*MOVES[0])), 13.0)
        psi = own_state(species, 0)
        order[species.name] = {
            'mean_change_of_the_port_record_when_the_order_is_exchanged': r6(rows[:, 0].mean()),
            'largest': r6(rows[:, 0].max()),
            'the_least_cost_level_alone_gives_each_port_record_to_within': r6(rows[:, 1].max()),
            'the_same_move_twice_in_either_order_below': bounded(
                [variation(record(same @ again @ psi), record(again @ same @ psi))], 1e-12)}
    out['order_of_two_moves'] = {'pairs_of_moves': 400, 'exposures': [8, 40], 'seed': ORDER_SEED,
                                 'read_after_waits': 64, **order}
    return out


def evolve_parts(generator):
    return np.linalg.eigh(generator)


def rechartings():
    waits = np.random.default_rng(WAIT_SEED).uniform(0, 200, 64)
    out = {'check': 'a framed load prepared in the state of port s is read, after the history, as a framed load '
                    'prepared in the state of port r(s); twelve ports, both species, exact evolution on the cell',
           'histories_found_by': 'a numerical search over sixteen moves and their exposures'}
    for name, (rotation, history) in HISTORIES.items():
        if tuple(rotation) not in {tuple(int(p) for p in g) for g in rotations()}:
            raise ArithmeticError(f'{name} is no rotation of the cell')
        entry = {'port_map': list(rotation), 'moves': len(history), 'total_exposure': r6(sum(t for _, _, t in history))}
        for species in law.FRAMED:
            basis = turns.code(species)
            inside = basis @ basis.conj().T
            free = [evolve(law.cell_cost(species), wait) for wait in waits]

            def record(state):
                return np.mean([np.abs(f @ state) ** 2 for f in free], axis=0)

            steps = [evolve(law.framed_cell_cost(species, moved(to, source)), exposure)
                     for source, to, exposure in history]
            worst, least, outside, untouched = 0.0, 1.0, 0.0, 0.0
            for port in range(PORTS):
                psi = own_state(species, port)
                goal = own_state(species, rotation[port])
                for step in steps:
                    psi = step @ psi
                worst = max(worst, variation(record(psi), record(goal)))
                least = min(least, float(abs(np.vdot(goal, psi)) ** 2))
                outside = max(outside, 1 - float(np.linalg.norm(inside @ psi) ** 2))
                untouched = max(untouched, variation(record(own_state(species, port)), record(goal)))
            entry[species.name] = {'port_records_agree_to_within': r6(worst), 'untouched_load_against_the_same_target': r6(untouched),
                                   'least_probability_of_the_target_state': r6(least),
                                   'largest_probability_outside_the_least_cost_level': r6(outside)}
        out[name] = entry
    return out


def repair():
    """The registered seam event on the registered loads of the cell, and the port turns along it."""
    event = {f'{a}, {b}': sorted({registered.native_event(a, b, coin) for coin in (0, 1)})
             for a, b in ((2, 0), (0, 2), (2, 1), (1, 0), (1, 1))}
    start = np.array([2, 0] * 6)
    runs, before = [], set()
    for seed in range(200):
        rng = np.random.default_rng(seed)
        loads, attempts, writes = start.copy(), 0, 0
        while ((loads - 1) ** 2).sum():
            if seed < 3:
                before.add(responses(loads))
            a, b = CELL_SEAMS[rng.integers(len(CELL_SEAMS))]
            new = registered.native_event(int(loads[a]), int(loads[b]), int(rng.integers(2)))
            writes += abs(int(loads[a]) - int(loads[b])) >= 2
            loads[a], loads[b] = new
            attempts += 1
        runs.append((attempts, writes))
    runs = np.array(runs)
    return {
        'registered_seam_event_outputs': {key: [list(pair) for pair in value] for key, value in event.items()},
        'start': 'two units on six ports and none on the other six; seams drawn at random',
        'runs': len(runs), 'runs_that_end_with_one_unit_per_port': int(len(runs)),
        'seam_attempts': [int(runs[:, 0].min()), int(np.median(runs[:, 0])), int(runs[:, 0].max())],
        'writes_on_a_difference_of_two': [int(runs[:, 1].min()), int(np.median(runs[:, 1])), int(runs[:, 1].max())],
        'port_turns_before_the_last_write_rank_and_closure': sorted(list(pair) for pair in before),
        'port_turns_on_the_settled_cell_rank_and_closure': list(responses(np.ones(PORTS))),
    }


SECTIONS = {'settled_cell': settled_cell, 'placements': placements, 'unit_of_registered_load': unit_of_registered_load,
            'port_service': port_service, 'rechartings': rechartings, 'repair': repair}


def run():
    return {name: section() for name, section in SECTIONS.items()}
