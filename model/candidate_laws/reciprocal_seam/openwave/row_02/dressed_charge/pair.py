"""Ground lines and a strict clearing transition in the compensated two-contact device."""

import argparse
import json
from math import exp, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import echo, path_clock, release, spectrum

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "pair.json"
ACTIVE = (6150, 6151, 6169, 6171)
SUPPORT = (6192, 6856, 6857, 6884, 6886, 6904)
ROUTE = (6169, 6171, 6168, 6192, 6148, 6151)
PAIR = (6, 5, 0, 4)
REFERENCE = (4, 5, 5, 4)
CHARGED = (5, 5, 4, 4)
H = path_clock.H


def geometry():
    w, boundary, _ = path_clock.source()
    mask = boundary.any(axis=1)
    edges = [tuple(x-1557800000 for x in edge) for edge, keep in zip(w["edges"], mask) if keep]
    sites = sorted(set(sum(edges, ())))
    d = np.zeros((len(sites), len(edges)))
    for k, (i, j) in enumerate(edges):
        d[sites.index(i), k] = 1
        d[sites.index(j), k] = -1
    axis, angle, omega = path_clock.axes(boundary[mask])
    inv = np.linalg.pinv(d)
    np.testing.assert_allclose(inv @ d + axis @ axis.T, np.eye(len(edges)), atol=1e-13)

    def field(word, bridge=None):
        charges = np.zeros(len(sites))
        for x, label in zip(ACTIVE, word, strict=True):
            charges[sites.index(x)] = CHARGE_THIRDS[label]
        for x in SUPPORT:
            charges[sites.index(x)] = 1
        if bridge is not None:
            charges[sites.index(bridge)] -= charges.sum()
        electric = inv @ charges
        np.testing.assert_allclose(d @ electric, charges, atol=1e-12)
        return electric

    kicks = axis / np.sqrt(2*path_clock.KAPPA*omega)
    return w, edges, angle, kicks, field


def centered_reference(edges, kicks, field):
    """Use one field frame for the four orderings of the two weak contacts."""
    shifts, potentials = [], []
    contacts = np.array([3*kicks[edges.index(x)] for x in (ACTIVE[:2], ACTIVE[2:])])
    for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)):
        # A lower moving from the first site to the second gives +3.
        word = (5-i, 4+i, 5-j, 4+j)
        e = field(word)
        potentials.append(e @ e / 36)
        shifts.append((.5-i)*contacts[0] + (.5-j)*contacts[1])
    np.testing.assert_allclose(potentials, [67/144, 71/153, 71/153, 67/144], atol=1e-13)
    return np.array(potentials), np.array(shifts)


def lines(frequencies, potentials, centers, gain, degree):
    """Rayleigh trial in a total-photon space, including exact boundary leakage."""
    shells = [spectrum.fock_shell(len(frequencies), n) for n in range(degree+2)]
    sizes = [len(s) for s in shells]
    diagonal = np.array([sum(frequencies[i] for i in w)
                         for shell in shells[:-1] for w in shell])
    size = len(diagonal)
    constants = centers**2 @ frequencies
    blocks, exits = [], []
    for center, energy, cost in zip(centers, potentials, constants, strict=True):
        coupling = center*frequencies
        up = [spectrum.creation(x, y, coupling) for x, y in zip(shells, shells[1:])]
        raising = sparse.block_diag(up[:-1], format="coo")
        raising = sparse.csr_matrix((raising.data, (raising.row+1, raising.col)),
                                    shape=(size, size))
        blocks.append(sparse.diags(diagonal+energy+cost+gain) - raising - raising.T)
        exits.append(up[-1])
    x = np.array([[0, 1], [1, 0]])
    contact = -gain/2 * (np.kron(np.eye(2), x) + np.kron(x, np.eye(2)))
    h = sparse.block_diag(blocks, format="csr") + sparse.kron(contact, sparse.eye(size))
    values, states = release.lowest(h)
    value = values[0]
    state = states[:, 0].reshape(4, size)
    error = np.linalg.norm(h @ state.ravel() - value*state.ravel())**2
    for out, row in zip(exits, state):
        error += np.linalg.norm(out @ row[-sizes[-2]:])**2
    # (a-c)†(a-c) >= N/2 - |c|². The remaining two independent odd
    # projectors give gap gain, the half oscillator has gap min(nu)/2.
    floor = min(potentials) - max(constants) + min(gain, min(frequencies)/2)
    residual = sqrt(error)
    if not value+residual < floor:
        raise ValueError("Reference line not isolated.")
    return dict(reference=value, residual=residual, second_lower=floor,
                sine_error=residual/(floor-value)), state, shells[:-1]


def clearing(edges, angle, kicks, field, target):
    """Follow either strict output with an active face step per booking."""
    stocks = {x: 0 for edge in edges for x in edge}
    stocks.update(zip(ACTIVE, PAIR))
    stocks.update(zip(SUPPORT, (1, 2, 3, 2, 3, 1)))
    initial = stocks.copy()
    incoming = field(PAIR)
    alpha = np.zeros(len(angle), dtype=complex)
    path = list(zip(ROUTE, ROUTE[1:]))
    for a, b in path + [ACTIVE[:2]] + [(j, i) for i, j in reversed(path)]:
        if (a, b) == ACTIVE[:2]:
            terms = repair_terms(stocks[a], stocks[b])
            accepted = [t for t in terms if (t.left, t.right) == (target[0], target[2])]
            probability = float(sum(t.amplitude**2 for t in accepted))
            term = accepted[0]
        else:
            term = swap_term(stocks[a], stocks[b])
        stocks[a], stocks[b] = term.left, term.right
        slot = edges.index(tuple(sorted((a, b))))
        flux = term.flux if a < b else -term.flux
        incoming[slot] += flux
        alpha = (alpha + flux*kicks[slot]) * np.exp(-1j*angle)
    initial.update(zip(ACTIVE, target))
    if stocks != initial or probability != .5:
        raise ValueError("The route does not clear both material defects.")
    # Longitudinal part of the transfer is independent of the intervening steps.
    np.testing.assert_allclose(incoming-field(target),
                               kicks @ np.linalg.lstsq(kicks, incoming, rcond=None)[0],
                               atol=1e-13)
    return alpha


def projection(coherent, state, shells):
    pieces = [np.array([exp(-np.vdot(coherent, coherent).real/2)])]
    for n, (x, y) in enumerate(zip(shells, shells[1:]), 1):
        pieces.append((spectrum.creation(x, y, coherent) @ pieces[-1])/n)
    return abs(state @ np.concatenate(pieces))**2


def four_arms(edges, field, kicks, nu, gain, reference, both):
    """Compare single and paired switches after subtracting the parked tree energy."""
    panels = []
    for root in (6857, 6859):
        readings = []
        for contact, words in (
            (ACTIVE[2:], ((5, 5, 5, 4), (5, 5, 4, 5))),
            (ACTIVE[:2], ((5, 4, 4, 4), (4, 5, 4, 4))),
        ):
            # The fully polarised contact has identical labels. Only the
            # other one moves. The tree keeps exactly its measured cut flux.
            static = [field(word, root) for word in words]
            va, vb = [e @ e / 36 for e in static]
            z = 3*kicks[edges.index(contact)]
            lines, _ = spectrum.spectrum(nu, z, vb-va, gain, degree=9)
            line = lines[0]
            readings.append(dict(
                active_contact=list(contact), static_costs=[va, vb],
                ground=va+line["energy"], residual=line["residual"],
                excess=va+line["energy"]-reference,
                ground_weight_on_first=line["input_weight"],
            ))
        minus, plus = readings
        interaction = both-reference-minus["excess"]-plus["excess"]
        panels.append(dict(
            root=root, negative=minus, positive=plus, interaction=interaction,
        ))
    return panels


def fringe(report, charge_energy, ref_energy, alpha, beta, nu, weight, gain):
    """Contrast of a random-delay comparison. Bound all spectator lines, including aliases."""
    tunes = (.551270, .554156, 19/34)
    periods = 65536
    gap = charge_energy - report["reference"]
    vacuum = exp(-np.vdot(beta, beta).real)
    off_floor = report["second_lower"]-report["reference"]-max(abs(gap-x) for x in tunes)
    if not 0 < off_floor < pi/H:
        raise ValueError("Unresolved excited line.")
    # With S in its field vacuum, R excited lines can alias only near a full
    # turn. Use a smaller high-energy cutoff and count its entire weight.
    high = charge_energy - max(tunes) + 2*pi/H - off_floor
    q = abs(alpha)**2
    moment = (ref_energy + gain + nu @ q)**2 + (nu**2) @ q + gain**2/2
    side = 1/(periods * sin(H*off_floor/2))**2
    leakage = (1-vacuum) + vacuum*(side + moment/high**2)
    ideal = vacuum * weight
    radius = report["residual"] + 1e-10
    bounds = []
    for tune in tunes:
        detune = abs(gap-tune)
        if (detune+radius)*H >= pi:
            raise ValueError("Requested tune outside the central band.")
        if detune <= 1e-5:
            x = periods*H*(detune+radius)/2
            if x >= pi:
                raise ValueError("Signal outside the first lobe.")
            low, high = (sin(x)/x)**2, 1.
        else:
            low, high = 0., min(1., 1/(periods*sin(H*(detune-radius)/2))**2)
        err = report["sine_error"] + 1e-10
        bounds.append(dict(tune=tune, interval=[
            max(0., (ideal-err)*low), min(1., (ideal+err)*high + leakage)
        ]))
    # Each retained result is the difference of two binary returns at
    # opposite analyzer phases. Union bound over both settings and three tunes.
    shots = 16384
    return dict(periods=periods, pairs_per_tune=shots,
                simultaneous_counting_radius=sqrt(2*log(1200)/shots),
                stationary_product=ideal, other_weight_bound=leakage,
                predictions=bounds)


def run(gain=1., degree=9):
    w, edges, angle, kicks, field = geometry()
    v, centers = centered_reference(edges, kicks, field)
    report, state, shells = lines(angle/H, v, centers, gain, degree)
    alpha = clearing(edges, angle, kicks, field, REFERENCE)
    beta = clearing(edges, angle, kicks, field, CHARGED)
    weight = projection(alpha+centers[2], state[2], shells)
    pair_field = field(PAIR)
    np.testing.assert_array_equal(field(CHARGED), pair_field)
    charge_energy = pair_field @ pair_field / 36
    pair = 16 + charge_energy
    gap = pair - report["reference"]
    return dict(
        run=w["run"], manifest_sha256=w["manifest_sha256"],
        active=[1557800000+i for i in ACTIVE], exchange_gain=gain,
        trial_degree=degree, pair_energy=pair, **report,
        pair_minus_reference=gap, even_part=gap/2,
        all_single_pair=charge_energy, all_single_gap=gap-16,
        all_single_even_part=(gap-16)/2,
        reservoir_subtracted=four_arms(edges, field, kicks, angle/H, gain,
                                       report["reference"], charge_energy),
        retained_mode_occupations=(abs(alpha)**2).tolist(),
        uncleared_mode_occupations=(abs(beta)**2).tolist(),
        comparison=fringe(report, charge_energy, v[2], alpha, beta, angle/H, weight, gain),
        conditional_ground_probability=weight,
        joint_ground_probability_from_even_pair=weight/8,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = dict(unit_gain=run(), half_gain=run(.5))
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    else:
        echo.verify(result, json.loads(RECEIPT.read_bytes()))
