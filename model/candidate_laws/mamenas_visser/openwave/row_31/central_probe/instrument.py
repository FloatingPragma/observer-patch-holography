"""Native host transfers and the central polarization clock on a measured path."""
from collections import deque
from itertools import pairwise
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law


def radial_path(board):
    parent = {0: None}
    distance = {0: 0}
    queue = deque([0])
    while queue:
        here = queue.popleft()
        for other in sorted(board.neighbours[here]):
            if other in parent:
                continue
            parent[other] = here
            distance[other] = distance[here] + 1
            queue.append(other)
    eccentricity = max(distance.values())
    farthest = min(p for p in parent if distance[p] == eccentricity)
    path = []
    while farthest is not None:
        path.append(int(farthest))
        farthest = parent[farthest]
    path.reverse()
    assert all(b in board.neighbours[a] for a, b in pairwise(path))
    assert [p for p in path[1:] if p in board.neighbours[0]] == [path[1]]
    return path


def native_turn(edge, s):
    generators = law.generators(*law.port_vectors())
    terms = law.seam_terms(*(generators[p % 12] for p in edge))
    op = law.seam_unitary(terms, s)
    return op, law.kraus(op)


def central_spin(edge, s):
    op, kraus = native_turn(edge, s)
    w = op[:3, :3]
    values, vectors = np.linalg.eig(w)
    blank = vectors[:, np.argmin(abs(values-1))]
    mark = vectors[:, np.argmin(np.angle(values))]
    z = np.vdot(mark, w @ mark)
    source_values, source_vectors = np.linalg.eig(op[3:, 3:])
    source = source_vectors[:,np.argmin(abs(source_values-1))]
    assert abs(np.vdot(blank, mark)) < 1e-12
    np.testing.assert_allclose(kraus[0][:3,:3] @ blank, blank, atol=1e-12)
    np.testing.assert_allclose(kraus[0][:3,:3] @ mark, z*mark, atol=1e-12)
    np.testing.assert_allclose(kraus[1][3:,3:] @ source, source, atol=1e-12)
    return z, blank, mark


def make_layers(length):
    """In route order, site 0 is the first host port; the center is excluded."""
    first = [(i, i+1) for i in range(0,length-1,2)]
    last = [(i, i+1) for i in range(1,length-1,2)]
    columns = [np.eye(length)[:, 0]]
    for i in range(1, length, 2):
        v = np.zeros(length)
        v[i:min(i+2,length)] = 1
        columns.append(v/np.linalg.norm(v))
    return first+last, np.column_stack(columns)


def site_step(wave, g, contacts, stops=None):
    """Coherent vacuum-referenced branch. A stopped negative has zero fringe."""
    wave = wave.copy()
    wave[0] *= g
    for a, b in contacts:
        if stops is not None:
            stops.append(float(abs(wave[a]-wave[b])**2/2))
        mean = (wave[a]+wave[b])/2
        wave[a] = mean
        wave[b] = mean
    return wave


def transfer(size, g):
    contacts, basis = make_layers(size)
    stepped = site_step(basis.astype(complex), g, contacts)
    return basis.conj().T @ stepped, basis


def template(length, g):
    r = 1/(2*g-1)
    v = np.ones(length,dtype=complex)
    for i in range(1,length):
        v[i] = g*r**((i+1)//2)
    return v/np.linalg.norm(v)


def poles(length, g):
    k, basis = transfer(length,g)
    values, modes = np.linalg.eig(k)
    keep = abs(values)>1e-10
    values, modes = values[keep], (basis@modes[:,keep])
    inds = np.argsort(np.angle(values))
    return values[inds], modes[:,inds]


def number(x):
    return round(float(x),12) + 0.


def pair(z):
    return [number(np.real(z)),number(np.imag(z))]


def mode_records(n,g):
    values, modes = poles(n,g)
    peak = g*g/(2*g-1)
    nearest = int(np.argmin(abs(values-peak)))
    v = modes[:,nearest]
    exact = template(n,g)
    poles_out = []
    for z, w in zip(values,modes.T,strict=True):
        poles_out.append({"complex":pair(z),"phase":number(np.angle(z)),
                          "radius":number(abs(z)),"first_site_mass":number(abs(w[0])**2),
                          "ipr":number(sum(abs(w)**4))})
    return {"active_poles":poles_out,"nearest_to_ray_pole":nearest,
            "template_initial_overlap":number(abs(np.vdot(v,exact))**2),
            "ray_pole":pair(peak),"tail_modulus":number(abs(1/(2*g-1))),
            "core_mass_first_three":number(sum(abs(v[:3])**2))}


def terminal(wave, reader, g, contacts, count):
    """The sign event precedes the terminal analyzer; each arm has equal prior."""
    survived = wave.copy()
    first_minus = []
    for _ in range(count):
        survived = site_step(survived,g,contacts,first_minus)
    admit = float(np.vdot(survived,survived).real)
    assert abs(sum(first_minus)+admit-1)<1e-11  # deterministic central booking
    contrast = np.vdot(reader, survived)
    accepted = (1+abs(contrast)**2)/2
    out = {"first_minus_mark_arm":[number(x) for x in first_minus],
           "positions_per_mark_start":[number(abs(x)**2) for x in survived],
           "survival_mark_arm":number(admit),"contrast":pair(contrast)}
    for label, value in (("X",contrast.real),("Y",contrast.imag)):
        out[label]=[number((accepted+value)/2),number((accepted-value)/2),
                    number(max(0,(admit-abs(contrast)**2)/2)),number((1-admit)/2)]
    return out, survived

