"""Test a booked antipodal port reference and a conditional charge-energy comparison."""

import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from ....coupled.joint_structure import FIELD, Z, chain, pulse, turns
from ....electric import CHARGE_THIRDS, DOUBLE, VACANT
from .router import ExchangeParityMeter, HERE, SITES, phase_reversal, require, witness


def balanced_port_word():
    """Compile the release's signed pi/6 pulses on the weak block of the local stock."""
    generators, opposite = turns()
    pairs = [(p, peer) for p, peer in enumerate(opposite) if p < peer]
    require(len(pairs) == 6 and all(opposite[peer] == p for p, peer in pairs),
            "The port frame must have six reciprocal antipodes")
    eye = DomainMatrix.eye(2, FIELD).to_dense()
    for p, peer in pairs:
        first, second = generators[p][1], generators[peer][1]
        require(first + second == eye and (first * second).is_zero_matrix,
                "Weak antipodal projectors do not partition the code")
    for exponent in (5, -5):
        factors = [pulse(generators[p], exponent) for pair in pairs for p in pair]
        word = chain(factors).extract([3, 4], [3, 4])
        require(word == eye.scalarmul(Z**(-6 * exponent)) == -eye,
                "Complete signed port word should give a common minus sign")
    # A local three-rung charge reference can implement each weak transition
    # i -> j in a fixed-total-charge block by shifting its rung by q(i)-q(j).
    # Check that both initially neutral-reference blocks admit both weak labels.
    weak_charges = CHARGE_THIRDS[4:6]
    rungs = {-3, 0, 3}
    for opening in weak_charges:
        require(all(opening - q in rungs for q in weak_charges), "Charge reference clips a pulse")
    return pairs


def neighbour_energy():
    """Evaluate the charge term on fixed compensators and a complete local enrolled neighbourhood."""
    data = json.loads((HERE.parent / "phase-aperture.json").read_bytes())
    radius = dict(data["sites"])
    edges = [(a, b) for a, b, rank, *_ in data["gateways"] if rank is not None]
    compensators = (1557806114, 1557806227, 1557806304)
    require(all(radius[s] < data["radius"] for s in SITES + compensators),
            "An active charge is on the camera boundary")
    # Their measured enrolled component admits a Gauss-balanced preparation:
    # route one unit of flux along a tree from each +1 compensator to the −3 stock.
    neighbours = {s: set() for s in radius}
    for a, b in edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    reached, todo = {SITES[0]}, [SITES[0]]
    while todo:
        for peer in neighbours[todo.pop()] - reached:
            reached.add(peer)
            todo.append(peer)
    require(set(SITES + compensators) <= reached, "The compensated chart is disconnected")
    require(all(neighbours[c].isdisjoint(SITES + compensators) for c in compensators),
            "A reference charge is adjacent to a source or another compensator")
    path = list(zip(SITES, SITES[1:]))
    fixed = dict.fromkeys(compensators, 1)

    def budget(charges, contacts):
        return sum(((charges.get(a, 0) + charges.get(b, 0))**2 for a, b in contacts), 0) * sp.Rational(1, 18)

    full = [budget({**fixed, s: -3}, edges) for s in SITES]
    source = [x - budget(fixed, edges) for x in full]
    isolated = [budget({s: -3}, path) for s in SITES]
    require(source == [sp.S.Half * len(neighbours[s]) for s in SITES], "Degree check failed")
    require(source == [1, 1, sp.Rational(3, 2), 1] and isolated == [sp.S.Half, 1, 1, sp.S.Half],
            "The enrolling geometry no longer gives this held comparison")
    return compensators, source, isolated


def replay():
    witness()
    pairs = balanced_port_word()
    compensators, full_energy, isolated = neighbour_energy()
    # Stationary mixed input with independent real/imaginary coherences and unequal populations.
    initial = sp.Matrix([[4, 1+sp.I], [1-sp.I, 2]]) / 6
    law = {}
    for left, right in ((VACANT, DOUBLE), (DOUBLE, VACANT)):
        meter = ExchangeParityMeter(left, right)
        first = meter.read(initial)
        require(first["odd"].probability == sp.Rational(1, 3), "Unexpected initial sign")
        for sign, reading in first.items():
            held = reading.surviving / reading.probability
            # All four owners carry one weak stock in every dressed word.
            # The complete booked word acts on A and returns the charge reference to neutral.
            common = -sp.eye(4)
            drives = {"balanced": common, "reversed": phase_reversal()}
            # Under a *supplied* static hold of the isolated ADDITIONAL term R,
            # use kappa*t/hbar=pi. Its common calibrated background cancels.
            for label, energy in (("three_bonds", isolated), ("all_enrolled", full_energy)):
                drives[label] = sp.diag(*(sp.exp(-sp.I * sp.pi * e) for e in energy))
            for name, drive in drives.items():
                repeat = meter.read(drive * held * drive.H)[sign].probability
                expected = {"balanced": 1, "reversed": 0, "three_bonds": 1, "all_enrolled": sp.S.Half}
                require(repeat == expected[name], f"Conditional {name} forecast failed on {sign}")
                require(law.setdefault(name, str(repeat)) == str(repeat), "Sign/orientation disagreement")
    return {"antipodal_ports": pairs, "signed_pi_over_six_complete_weak_action": "-I",
            "first_odd_even_for_mixed_input": ["1/3", "2/3"],
            "compensator_owners": compensators, "source_R_above_fixed_reference_CABD": list(map(str, full_energy)),
            "three_bond_R_CABD": list(map(str, isolated)),
            "second_sign_repeats_given_either_first": law,
            "scope": "Coherent booked port words use a retained charge reference. The R-only hold at "
                     "kappa*t/hbar=pi is a declared sensitivity control, without a measured work or proper-time law."}


if __name__ == "__main__":
    print(json.dumps(replay(), separators=(",", ":")))
