"""An orbital doublet above an all-upper reference on three Level 4 spokes."""

from fractions import Fraction as F
from functools import cache
import json
from math import asin, log, pi, sqrt

import numpy as np

from .phase_consistency import doubled_errors
from ....electric import repair_terms, swap_term
from . import fork, medium_source as source

DONOR, HUB, A, B, C = OWNERS = (10, 9, 11, 14, 262)
LEAVES = (A, B, C)
SPOKES = tuple((HUB, i) for i in LEAVES)
U, L = source.U, source.L
HAND = F(1, 3)


@cache
def aperture(support=57, displaced=False):
    """Use the same strict source in both mountings. Root tree cuts at 10."""
    if support not in (8, 57):
        raise ValueError("Choose one of the enrolled return contacts.")
    source.aperture(8)  # checks the Level 4 manifest-bound primary birth
    w, _ = fork.source()
    edges = ((10, 11), (11, 9), (9, 14), (9, 262),
             ((11, 8) if displaced else (14, 2)), (262, 263),
             (10 if support == 57 else 11, support))
    owners = {10}
    for i, j in edges:
        if i not in owners or j in owners or j not in w["peers"][i, w["enrolled"][i]]:
            raise ValueError("Expected a tree of admitted comparisons.")
        owners.add(j)
    enrolled = {tuple(sorted((i, int(j)))) for i in owners
                for j in w["peers"][i, w["enrolled"][i]]}
    closed = sorted(enrolled - {tuple(sorted(e)) for e in edges})
    return edges, tuple(closed)


def labels(site, support, displaced=False):
    # All five weak sites have the same occupied load after the primary write.
    return {**{i: L if i == site else U for i in OWNERS},
            support: 1, (8 if displaced else 2): 2, 263: 3}


def kick(edges, word, i, j, primary=False):
    """Check the outward current on the booking and both copies of every cut."""
    past = source.transport(edges, word)
    forward = (i, j) in past
    flux = past[i, j] if forward else -past[j, i]
    terms = (repair_terms(word[i], word[j], flux) if primary else
             (swap_term(word[i], word[j], flux),))
    for term in terms:
        result = {**word, i: term.left, j: term.right}
        after = past.copy()
        if forward:
            after[i, j] = term.flux
        else:
            after[j, i] = -term.flux
        if after != source.transport(edges, result):
            raise ValueError("A cut disagrees with the charged write.")
        yield result, term


def circuit(support, displaced=False):
    """Regenerate the entire five-position instrument from local writes."""
    edges, closed = aperture(support, displaced)
    words = [labels(i, support, displaced) for i in OWNERS]
    initial = {**words[0], DONOR: 6, A: 0}
    columns = np.zeros((2, 5))
    for word, term in kick(edges, initial, DONOR, A, primary=True):
        coin, contrast = term.collar
        if contrast != 2:
            raise ValueError("A different primary was selected.")
        columns[coin, words.index(word)] += float(term.amplitude)
    fields = [tuple(flux[e] for e in edges)
              for flux in (source.transport(edges, word) for word in words)]
    costs = tuple(F(sum(x*x for x in line), 36) for line in fields)
    gates = {}
    for i, j in ((DONOR, A), *SPOKES):
        action = np.zeros((5, 5))
        for column, word in enumerate(words):
            (item,) = kick(edges, word, i, j)
            action[words.index(item[0]), column] = 1
        gates[i, j] = action
    return columns, fields, costs, gates, closed


def spectrum(support, gain, displaced=False):
    """Leave every spoke open and store the reciprocal stock on the donor."""
    _, _, costs, gates, _ = circuit(support, displaced)
    changes = [x-costs[0] for x in costs]
    h = np.diag(np.array(changes, dtype=float))
    for edge in SPOKES:
        h += float(gain)/2*(np.eye(5)-gates[edge])
    values, states = np.linalg.eigh(h[1:, 1:])
    weights = states[1]**2
    return h, values, weights, changes


def exchanges(gates):
    """Physical transpositions of two terminal records, returning the hub."""
    a, b, c = (gates[e] for e in SPOKES)
    return a @ b @ a, b @ c @ b, c @ a @ c


ROUTES = ((A, A, B, B, C, C), (A, B, A, C, C, None),
          (B, C, B, A, A, None), (C, A, C, B, B, None))


def stepped(support, matched=True):
    """Include the free electric step after *each* booked swap or wait."""
    _, _, costs, gates, _ = circuit(support)
    if not matched:
        # Omit the round trip of the third terminal from each transposition.
        routes = [ROUTES[0], *(r[:3]+(None,)*3 for r in ROUTES[1:])]
    else:
        routes = ROUTES
    phase = np.diag(np.exp(-1j*float(HAND)*np.array(costs, float)))
    output = []
    for route in routes:
        op = np.eye(5)
        for i in route:
            if i is not None:
                op = gates[HUB, i] @ op
            op = phase @ op
        output.append(op)
    return tuple(output)


def sector(gates):
    """Two charged orientations with zero net amplitude at the hub."""
    # The cycle has eigenvalue 1 on donor, hub and uniform terminal word.
    ab, bc, ca = exchanges(gates)
    cycle = ab @ bc
    return (2*np.eye(5)-cycle-cycle.T)/3


def turns(gates):
    """Raw controlled paths, including failure Kraus operators."""
    ab, bc, ca = exchanges(gates)
    return ab, (bc-ca)/2, (bc+ca)/2


def polarimeter(gates, incident):
    """Input is normalized. Joint probabilities include selector failures."""
    if incident.shape != (5,) or not np.isclose(np.linalg.norm(incident), 1):
        raise ValueError("Expected one normalized incoming word.")
    a, b, fail = turns(gates)
    return order_counts(a, b, fail, incident)


def order_counts(a, b, fail, incident):
    """Recombine both orders coherently, including the rejected selector."""
    out = {}
    for name, k in (("accept", b), ("reject", fail)):
        for port, s in (("plus", 1), ("minus", -1)):
            amp = (a @ k+s*k @ a) @ incident / 2
            out[name+"_"+port] = np.abs(amp)**2
    return out


def triangle(gates):
    """Three successive minus filters in a controlled loop against idle."""
    ab, bc, ca = exchanges(gates)
    p, q, r = ((np.eye(5)-x)/2 for x in (ab, bc, ca))
    incoming = p[:, 2]*sqrt(2)
    result = p @ r @ q @ incoming
    return float(incoming @ result), float(result @ result)

SHOTS = 2**15
DELAYS = tuple(2**j for j in range(19))
PANELS = 2*2*(1+len(DELAYS))*2*2  # mountings, gains, delays, terminals, quadratures


def signs(wave, site, hand):
    """Plus, minus, outside for an interference reading with the donor."""
    a, b = wave[0], wave[OWNERS.index(site)]
    plus = abs(a+hand*b)**2/2
    minus = abs(a-hand*b)**2/2
    return np.array([plus, minus, max(0., 1-plus-minus)])


def count(support, gain, rng):
    """No preparation filter. Keep every address, including the two bright modes."""
    h, *_ = spectrum(support, gain)
    cols, _, costs, *_ = circuit(support)
    # Either collar, with the electric factor of the loading comparison.
    incoming = sqrt(2)*cols[0]*np.exp(-1j*float(HAND)*np.array(costs, float))
    values, states = np.linalg.eigh(h)
    paths = stepped(support)[:2]
    data = []
    for n in (0, *DELAYS):
        wave = states @ (np.exp(-1j*n*float(HAND)*values)*(states.T @ incoming))
        data.append([[rng.multinomial(SHOTS, signs(path @ wave, A, hand))
                      for hand in (1, -1j)] for path in paths])
    return np.array(data)


def decode(data):
    """Remove the shared source phase by the zero-delay comparison."""
    if (data.shape != (len(DELAYS)+1, 2, 2, 3) or np.any(data < 0)
            or not np.all(data.sum(axis=-1) == SHOTS)):
        raise ValueError("Incomplete terminal counts.")
    means = (data[..., 0]-data[..., 1])/SHOTS
    x, y = (means[:, 1]-means[:, 0]).T
    z = x+1j*y
    error = 2*sqrt(2)*sqrt(2*log(2*PANELS/.01)/SHOTS)
    if np.max(abs(abs(z)-1)) > error:
        raise ValueError("The pair difference is inconsistent with one line.")
    angle = 2*asin(error)
    errors = (-angle, angle)
    last = 0.
    for j, phase in enumerate(np.angle(z[0]*z[1:].conj())):
        if j == 0:
            if abs(phase)+angle >= pi:
                raise ValueError("First comparison is aliased.")
        else:
            phase += 2*pi*round((2*last-phase)/(2*pi))
            errors = doubled_errors(errors, phase-2*last, angle, "Inconsistent successive clock readings.")
        last = phase
    return tuple(float((last+s*angle)/(HAND*DELAYS[-1])) for s in (-1, 1))


def run():
    rng = np.random.default_rng(2026120113)
    records = []
    for support in (57, 8):
        columns, fields, costs, gates, closed = circuit(support)
        for gain in (F(1), F(1, 2)):
            h, values, weights, changes = spectrum(support, gain)
            line = gain/2+changes[2]
            p = sector(gates)
            np.testing.assert_allclose(h @ p, float(line)*p, atol=1e-14)
            lo, hi = decode(count(support, gain, rng))
            if not lo < line < hi:
                raise ArithmeticError("Terminal readings disagree with the energy meter.")
            records.append(dict(support=support, closed=closed, cuts=fields, gain=str(gain),
                                line=str(line), interval=(lo, hi), bright=values[[0, -1]].tolist(),
                                bright_weights=weights[[0, -1]].tolist()))
    incoming = p[:, 2]/np.linalg.norm(p[:, 2])
    controls = []
    for matched in (True, False):
        idle, ab, bc, ca = stepped(8, matched)
        out = order_counts(ab, (bc-ca)/2, (bc+ca)/2, incoming)
        controls.append({k: float(sum(v)) for k, v in out.items()})
    _, displaced, _, _ = spectrum(57, 1, displaced=True)
    return dict(records=records, displaced=displaced.tolist(), order={k: v.tolist() for k, v in
                polarimeter(gates, incoming).items()}, stepped=controls, loop=triangle(gates))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
