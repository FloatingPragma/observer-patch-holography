"""Registered Ramsey readout and a one-load interferometer made from addressed seams."""
from functools import lru_cache

import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import law


def check(actual, expected, message):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10, equal_nan=False, err_msg=message)


@lru_cache(maxsize=None)
def blank_pulse(species, sixths):
    """Reduce only after checking every blank input against every written output."""
    seam = law.seam_at(0, species.rule, species.kappa)
    outgoing = expm((-1j * np.pi * sixths / 6) * seam.h) @ seam.J
    reduced = seam.J.conj().T @ outgoing
    check(outgoing, seam.J @ reduced, 'the pulse left a written collar')
    check(reduced.conj().T @ reduced, np.eye(len(seam.loads)), 'loss on the blank collar')
    return reduced


def source_pulse(sixths):
    source = law.seam_at(0, law.REGISTERED.rule, law.REGISTERED.kappa)
    pair = [source.loads.index(s) for s in ((2, 1), (1, 2))]
    pulse = blank_pulse(law.REGISTERED, sixths)[np.ix_(pair, pair)]
    check(pulse.conj().T @ pulse, np.eye(2), 'registered pulse lost an output')
    return pulse


def port_pulse(species, cost, a, b, sixths):
    """Rephase the full blank one-load block by the transfer phase of the selected seam."""
    if tuple(sorted((a, b))) not in law.CELL_SEAMS:
        raise ValueError('probe pulse requires a native seam')
    phase = -2 * cost[b, a]
    check(abs(phase), 1, 'nonunit link')
    local = blank_pulse(species, sixths)
    order = [law.EXCLUSION_LOADS.index(s) for s in ((1, 0), (0, 1))]
    vacuum = law.EXCLUSION_LOADS.index((0, 0))
    out = np.eye(law.PORTS, dtype=complex) * local[vacuum, vacuum]
    phases = np.array([1, phase])
    out[np.ix_((a, b), (a, b))] = phases[:, None] * local[np.ix_(order, order)] * phases.conj()
    check(out.conj().T @ out, np.eye(law.PORTS), 'probe pulse lost an output')
    return out


def _cycle(face, start):
    i = face.index(start)
    return face[i:] + face[:i] + (start,)


@lru_cache(maxsize=None)
def itinerary(faces, repeats, active=None, bypass=None):
    """Route one arm through one or two faces; keep every pulse away from the reference port."""
    board = law.cell()
    if len(faces) not in (1, 2) or any(f not in law.faces() for f in faces) or repeats < 0:
        raise ValueError('expected one or two oriented cell faces and a nonnegative winding')
    occupied = set().union(*faces)
    candidates = [(a, z) for a in sorted(faces[0]) for z in sorted(board.neighbours[a]) if z not in occupied]
    a, z = next((p for p in candidates if (active is None or p[0] == active)
                 and (bypass is None or p[1] == bypass)), (None, None))
    if a is None:
        raise ValueError('no native active and bypass pair for these faces')
    graph = nx.Graph()
    graph.add_edges_from(board.seams)
    graph.remove_node(z)
    walk = [a]
    for face in faces:
        route = min((nx.shortest_path(graph, a, target) for target in face), key=lambda path: (len(path), path))
        cycle = _cycle(face, route[-1])
        walk.extend(route[1:])
        walk.extend(cycle[1:] * repeats)
        walk.extend(route[-2::-1] if len(route) > 1 else [])
    for u, v in zip(walk, walk[1:]):
        if z in (u, v) or v not in board.neighbours[u]:
            raise ArithmeticError('the active path touches the bypass or uses a nonseam')
    return a, z, tuple(walk)


def path_operator(species, cost, walk):
    result = np.eye(law.PORTS, dtype=complex)
    for a, b in zip(walk, walk[1:]):
        result = port_pulse(species, cost, a, b, 6) @ result
    return result


def fixture():
    a, b = law.CELL_SEAMS[0]
    hole = min(set(range(law.PORTS)) - {a, b})
    first = np.ones(law.PORTS, dtype=int)
    first[a], first[hole] = 2, 0
    second = first.copy()
    second[a], second[b] = first[b], first[a]
    face = next(f for f in law.faces() if a in f and b not in f and hole not in f)
    active, bypass, path = itinerary((face,), 1, active=a)
    return (first, second), face, active, bypass, path


def joint_run(species):
    sources, face, a, z, path = fixture()
    costs = [law.framed_cell_cost(species, n) for n in sources]
    eye = np.eye(law.PORTS, dtype=complex)
    initial = eye[:, z]
    split, close = source_pulse(3), source_pulse(9)
    probe_close = port_pulse(species, costs[0], a, z, 9)
    check(close @ split, np.eye(2), 'registered inverse')
    reverse = [path_operator(species, h, path[::-1]) for h in costs]
    loops = [path_operator(species, h, path) for h in costs]
    phases = []
    for source, loop, undo in zip(sources, loops, reverse, strict=True):
        phase = np.exp(2j*np.pi * species.load * (sum(source[list(face)]) + 30)/60)
        check(loop[:, a], phase * eye[:, a], 'oriented probe phase disagrees with prescribed face')
        check(loop[:, z], initial, 'the reference arm moved')
        check(undo @ loop, eye, 'reversed circuit fails to undo the transfers')
        phases.append(phase)
    half_period = 30 // abs(species.load)
    gate = [np.linalg.matrix_power(loop, half_period) for loop in loops]
    for s, g in enumerate(gate):
        check(g[:, [z, a]], eye[:, [z, a]] * [1, (-1)**s], 'logical controlled sign failed')
    probabilities = []
    for sixths in range(7):
        probe = port_pulse(species, costs[0], a, z, sixths) @ initial
        # A registered pi swap sets the second sharp source and the second
        # swap restores the first before the common probe analyser.
        check(source_pulse(6), [[0, 1], [1, 0]], 'sharp registered source setting')
        tags = np.array([g @ probe for g in gate])
        tag_reads = abs(tags @ probe_close.T)**2
        tau = sixths * np.pi/6
        expected_reads = np.zeros_like(tag_reads)
        expected_reads[:, a] = (1 + np.array([-1, 1]) * np.sin(tau))/2
        expected_reads[:, z] = 1 - expected_reads[:, a]
        check(tag_reads, expected_reads, 'incorrect port for the sharp-source analyser')
        D = abs(tag_reads[0] - tag_reads[1]).sum()/2
        # Rows = source positions, columns = all twelve probe positions.
        marked = split[:, :1] * tags
        joint = abs(close @ marked)**2
        source_return = joint[0].sum()
        C = 2 * source_return - 1
        check([C, D, C*C + D*D], [np.cos(tau), np.sin(tau), 1], 'port-record complementarity')
        w = np.sin(tau/2)**2
        expected = np.zeros_like(joint)
        expected[0,z], expected[1,a] = 1-w, w
        check(joint, expected, 'wrong joint port outcome or leakage')
        # Retaining a classical which-source copy removes both off-diagonals.
        dephased = abs(close)**2 @ abs(marked)**2
        check(dephased.sum(axis=1), [.5,.5], 'dephasing control')
        refocused = np.array([np.linalg.matrix_power(undo, half_period) @ branch
                              for undo, branch in zip(reverse, marked, strict=True)])
        check(close @ refocused, np.outer([1, 0], probe), 'inverse path failed to refocus the source')
        check((abs(close)**2 @ abs(refocused)**2).sum(axis=1), [.5, .5],
              'a retained source copy should prevent refocusing')
        check(abs((close @ (split[:, :1] * (gate[0] @ probe)[None,:]))[0])**2,
              abs(gate[0] @ probe)**2, 'source-independent field failed to return the registered input')
        probabilities.append({'preparation_in_sixths_of_pi': sixths, 'registered_return': round(float(source_return),10),
                              'probe_active_given_x_y': tag_reads[:, a].round(10).tolist(),
                              'probe_readout_TV': round(float(D),10)})
        for r in range(2*half_period+1):
            for operators, sign in ((loops, 1), (reverse, -1)):
                branches = np.array([np.linalg.matrix_power(g, r) @ probe for g in operators])
                actual = abs(close @ (split[:, :1] * branches))**2
                relative = (phases[1]*phases[0].conjugate())**(sign*r)
                expected = np.zeros_like(actual)
                expected[0,z] = 1-w
                expected[0,a] = w*(1+relative.real)/2
                expected[1,a] = w*(1-relative.real)/2
                check(actual, expected, 'wrong winding-dependent joint port records')
    return {'source_seam': list(law.CELL_SEAMS[0]), 'active_path': list(path), 'bypass': z,
            'controlled_sign_circuits': half_period, 'readings': probabilities}
