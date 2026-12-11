"""Reconstruct transported charge and energy from signed local projector comparisons."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ..free_scale import flight


HERE = Path(__file__).resolve().parent
SETTINGS = tuple(map(sp.Rational, ("1/4", "1/3", "1/2", "2/3")))


def projectors(size):
    eye = sp.eye(size)
    bonds = []
    for i in range(size - 1):
        odd = eye[:, i] - eye[:, i + 1]
        bonds.append(odd * odd.T / 2)
    return bonds


def probability(state, effect):
    # All entries use the same omitted 1/sqrt(size) normalization.
    return sp.expand((state.H * effect * state)[0]) / state.rows


def acquire(setting, size):
    """Uniform charged word with a relative phase on each successive receiver."""
    phase = sp.expand_complex((1 + sp.I * setting) / (1 - sp.I * setting))
    state = sp.Matrix([sp.expand(phase**i) for i in range(size)])
    bonds = projectors(size)
    assert probability(state, sp.eye(size)) == 1
    odd = [probability(state, bond) for bond in bonds]
    interrogations = []
    for i, bond in enumerate(bonds):
        signs = []
        for sign in (1, -1):
            # U+ = I-P-iP. Swapping the sign reverses the relative quarter turn.
            after = (state - (1 + sign * sp.I) * (bond * state)).applyfunc(sp.expand)
            addresses = [sp.expand(z.conjugate() * z) / size for z in after]
            assert sum(addresses) == 1
            result = {"addresses": addresses}
            if i + 1 < len(bonds):
                result["odd_at_next_bond"] = probability(after, bonds[i + 1])
            signs.append(result)
        interrogations.append(signs)
    return {"odd_at_release": odd, "quarter_turns": interrogations}


def read(bank, gain):
    """Use only the terminal address and odd-port comparisons in clock units."""
    work = gain * sum(bank["odd_at_release"])
    velocity = sp.S.Zero
    energy_flow = sp.S.Zero
    for forward, inverse in bank["quarter_turns"]:
        delta = [p - q for p, q in zip(forward["addresses"], inverse["addresses"], strict=True)]
        velocity += gain * sum(i * d for i, d in enumerate(delta)) / 2
        if "odd_at_next_bond" in forward:
            energy_flow += gain**2 * (forward["odd_at_next_bond"] - inverse["odd_at_next_bond"]) / 2
    return work, velocity, energy_flow


def speed_squared(row, rest):
    work, velocity, flow = row
    return (rest * velocity + flow)**2 / (work * (2 * rest + work))


def shell_comparison(rows):
    """Test a shared rest energy and speed without using impulse settings in the fit."""
    rest = sp.Symbol("M")
    speeds = [speed_squared(row, rest) for row in rows]
    def equal_speed(a, b):
        numerator = sp.together(a - b).as_numer_denom()[0]
        return sp.Poly(numerator, rest).primitive()[1]
    first = equal_speed(*speeds[:2])
    intervals = first.intervals(eps=sp.Rational(1, 10**12))
    positive = [(a, b) for (a, b), multiplicity in intervals if a > 0]
    return {
        "first_two_positive_fits": [
            {"rest_interval": [str(lo), str(hi)],
             "speed_squared_at_midpoint": [round(float(s.subs(rest, (lo + hi) / 2)), 9) for s in speeds]}
            for lo, hi in positive
        ],
        "common_polynomial_degree_after_each_held_read": [
            sp.gcd(first, equal_speed(speeds[0], candidate)).degree() for candidate in speeds[2:]
        ],
    }


def run():
    source = (HERE.parent / "free_scale/words.json").read_text(encoding="utf-8")
    words = json.loads(source)
    path = words["path"]
    assert len(path) == 6 and len(set(path)) == 6
    assert flight.instruments(words)["balanced"] == [0] * len(path)
    # Every seam separately has constant squared field along the balanced guide.
    squares = [[sp.Rational(x)**2 for x in word["field"]] for word in words["balanced"]["words"]]
    assert all(s == squares[0] for s in squares)
    banks = [acquire(t, len(path)) for t in SETTINGS]
    printed = [read(bank, sp.S.One) for bank in banks]
    half = [read(bank, sp.Rational(1, 2)) for bank in banks]
    # Assign all six load-contrast readings to bond midpoints on the same path
    # coordinate, including the closing bond with its exchange parked.
    load_moments = []
    for word in words["balanced"]["words"]:
        loads = [int(word["stocks"][words["sites"].index(site)] != 0) for site in path]
        contrasts = [8 * (load - loads[(i + 1) % len(path)])**2 for i, load in enumerate(loads)]
        assert sum(contrasts) == 16
        load_moments.append(sum(amount * sp.Rational(i + (i + 1) % len(path), 2)
                                for i, amount in enumerate(contrasts)))
    # On a uniform phase ramp every bond carries the same instantaneous
    # charge current. The change in any diagonal moment telescopes.
    midpoint_shift = (load_moments[-1] - load_moments[0]) / (len(path) - 1) - 16
    midpoint_rows = [(w, v, f + midpoint_shift * v) for w, v, f in printed]
    return {
        "run": words["run"], "manifest_sha256": words["manifest_sha256"],
        "word_receipt_sha256_lf": sha256(source.encode()).hexdigest(),
        "source": words["source_owners"], "holders": path,
        "tan_half_phase": SETTINGS, "terminal_probabilities": banks,
        "columns": ["work", "charge_velocity", "exchange_energy_flow"],
        "printed": printed, "half_charged_gain": half,
        "shell": shell_comparison(printed), "half_gain_shell": shell_comparison(half),
        "midpoint_load_moments": load_moments, "midpoint_flow_shift_per_velocity": midpoint_shift,
        "midpoint_shell": shell_comparison(midpoint_rows),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    options = parser.parse_args()
    receipt = json.dumps(run(), default=str, indent=2) + "\n"
    target = HERE / "readings.json"
    if options.write:
        target.write_text(receipt, encoding="utf-8")
    elif json.loads(receipt) != json.loads(target.read_text(encoding="utf-8")):
        raise SystemExit("Energy-flow comparison differs from the deposited predictions")
