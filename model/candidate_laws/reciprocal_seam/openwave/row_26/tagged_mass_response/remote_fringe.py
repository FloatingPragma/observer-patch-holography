"""Infer a held coherence and material energy from three finite-action charge-count banks."""

import argparse
from fractions import Fraction as Q
import json
from math import factorial, isqrt

import numpy as np

from . import measure, ramsey
from .source_patch import load_sources


ACTION = Q(1, 112)
SHOTS = 2**55
DEGREE = 6
SEED = 262720261209


def sqrt_upper(value):
    """Round a nonnegative rational square root upward on a binary grid."""
    scale = 2**64
    squared = value * scale**2
    return Q(isqrt(squared.numerator // squared.denominator) + 1, scale)


def certified_probability(squares, squared_scale, terminal_norm2, action):
    """Enclose one receiver probability for a normalized real source at positive action."""
    if action <= 0 or terminal_norm2 < 0 or squared_scale <= 0:
        raise ValueError("Invalid scale or action for the receiver enclosure")
    # K=H-135/2. For a real opening the cosine and sine remainders start at
    # degrees eight and seven. terminal_norm2 is the squared norm of K^6 psi.
    bound = sqrt_upper(terminal_norm2)
    errors = [bound * ramsey.CENTER**(k-DEGREE) * action**k / factorial(k)
              for k in (8, 7)]
    parts = [Q(s, squared_scale) for s in squares]
    centre = sum(parts)
    radius = sum(e*(2*sqrt_upper(p)+e) for p,e in zip(parts,errors,strict=True))
    if not 0 < centre-radius <= centre+radius < 1:
        raise ArithmeticError("Invalid certified receiver probability")
    return centre, radius


def sharp_port(acts, opening, receiver, action):
    """Return the rational Taylor centre and absolute probability error for a sharp word."""
    vectors = ramsey.powers(acts, opening, Q(1), DEGREE)
    scale, amplitudes = ramsey.amplitudes(vectors, action)
    norm2 = Q(sum(coefficient**2 for coefficient in vectors[-1].values()), 4**DEGREE)
    squares = [0, 0]
    for (positions, _), (real, imag) in amplitudes.items():
        if positions[4] == receiver:
            squares[0] += real**2
            squares[1] += imag**2
    return certified_probability(squares, scale**2, norm2, action)


def port_banks(acts, parked, moved, receiver):
    """Certified joint-release probabilities after routing the two arms to park and birth."""
    a = ramsey.powers(acts, parked, Q(1), DEGREE)
    b = ramsey.powers(acts, moved, Q(1), DEGREE)
    scale, left = ramsey.amplitudes(a, ACTION)
    _, right = ramsey.amplitudes(b, ACTION)
    terminal = a[-1].keys() | b[-1].keys()
    result = {}
    for sign in (-1, 1):
        norm2 = Q(sum((a[-1].get(w, 0) + sign*b[-1].get(w, 0))**2 for w in terminal),
                  2 * 4**DEGREE)
        squares = [0, 0]
        for w in left.keys() | right.keys():
            if w[0][4] == receiver:
                x, y = left.get(w, (0, 0)), right.get(w, (0, 0))
                for i in range(2):
                    squares[i] += (x[i] + sign*y[i])**2
        result[sign] = certified_probability(squares, 2*scale**2, norm2, ACTION)
    return result


def binomial_error(n, probability_cap, systematic, exponent):
    """Two-sided Bernstein allowance plus the certified simulation error."""
    if not 0 < probability_cap <= 1 or not systematic >= 0:
        raise ValueError("Invalid probability cap or systematic uncertainty")
    variance_term = Q(2*exponent, n)*Q(probability_cap)
    return sqrt_upper(variance_term) + Q(2*exponent, 3*n) + Q(systematic) + Q(1, 2**52)


def read_energy(counts, n, probability_cap, systematic, sharp_energy):
    """Decode two calibration banks and one anonymous bank in measured contact units."""
    if (type(n) is not int or n <= 0 or len(counts) != 3 or
            any(type(c) is not int or not 0 <= c <= n for c in counts)):
        raise ValueError("The three binary banks require complete nonnegative integer counts")
    # A two-sided binomial Bernstein bound with x=7 covers the three banks
    # simultaneously with failure probability <=6 exp(-7)<0.01.
    error = binomial_error(n, probability_cap, systematic, 7)
    box = [(Q(c,n)-error,Q(c,n)+error) for c in counts]
    minus, plus, held = box
    if max(minus[0], plus[0]) <= min(minus[1], plus[1]):
        raise ValueError("Calibration counts do not resolve opposite parities")
    # The mixture fraction is (p_held - p_minus)/(p_plus - p_minus).
    fractions = [(h-m)/(p-m) for h in held for p in plus for m in minus]
    lo, hi = max(0,min(fractions)), min(1,max(fractions))
    if lo > hi:
        raise ValueError("Held bank lies outside the calibrated family")
    # On the original equal-work side seam the native exchange separates the parities by one.
    odd_energy = sharp_energy + Q(1,2)
    return (lo,hi), (odd_energy-hi,odd_energy-lo)


def run():
    graph, sources, targets = load_sources()
    acts = measure.generator(graph)
    side = min(set(graph[measure.PARTNER]) - {measure.BIRTH})
    parked, side_word = sources["park"], sources[str(side)]
    if side_word not in acts(parked)[3] or parked[1] != side_word[1]:
        raise ValueError("The chosen source seam does not exchange the neutral pair records")
    # Three native full exchanges permute the two leaves, fixing the parked word.
    # Check the word and electric registers on every starting alternative.
    def routed(word):
        for neighbour in (side, measure.BIRTH, side):
            owner = word[0][3]
            if owner == measure.PARTNER or owner == neighbour:
                target = neighbour if owner == measure.PARTNER else measure.PARTNER
                positions = (*word[0][:3], target, word[0][4])
                other = (positions,word[1])
                if other not in acts(word)[3]:
                    raise ValueError("Neutral routing changed another recorded degree of freedom")
                word = other
        return word
    if routed(parked) != parked or routed(side_word) != sources[str(measure.BIRTH)]:
        raise ValueError("Wrong neutral routing")
    panel = port_banks(acts, routed(parked), routed(side_word), targets[0])
    # Positive and negative are retained outcomes of the local exchange-parity preparation.
    weight = Q(7,8)
    probabilities = [panel[-1][0], panel[1][0], (1-weight)*panel[-1][0]+weight*panel[1][0]]
    systematic = max(e for _,e in panel.values())
    cap = Q(1,48000)
    if max(probabilities)+systematic >= cap:
        raise ValueError("Receiver probability exceeds the predeclared count-variance bound")
    rng = np.random.default_rng(SEED)
    counts = [int(rng.binomial(SHOTS,float(p))) for p in probabilities]
    sharp = json.loads(measure.DATA.read_bytes())["variants"]
    sharp_energy = Q(sharp["park"]["complete_material_energy"])
    if Q(sharp[str(side)]["complete_material_energy"]) != sharp_energy:
        raise ArithmeticError("The two source positions require an equal-energy sharp calibration")
    fraction, energy = read_energy(counts,SHOTS,cap,systematic,sharp_energy)
    # Reveal the independent full material teller on the original words.
    p, s = [measure.propagate(acts, {word: Q(1)}, 0) for word in (parked,side_word)]
    diagonal = (p[parked]+s[side_word])/2
    expected = diagonal + (2*weight-1)*(p[side_word]+s[parked])/2
    if not diagonal-Q(1,2) < energy[0] <= expected <= energy[1] < diagonal:
        raise ArithmeticError("The finite counts fail to resolve the held material energy")
    return dict(release=measure.RELEASE, manifest_sha256=measure.MANIFEST,
                original_neutral_seam=[measure.PARTNER,side], charged_receiver=targets[0],
                common_action=str(ACTION), electric_gain=0, shots_per_bank=SHOTS, seed=SEED,
                original_sharp_energy=str(sharp_energy),
                order=["negative_exchange_parity","positive_exchange_parity","held"],
                arrival_counts=counts, other_counts=[SHOTS-c for c in counts],
                model_probability_intervals=[ramsey.enclosure(p-e,p+e,10**16) for p,e in panel.values()],
                held_positive_parity_fraction=ramsey.enclosure(*fraction),
                original_energy_interval=ramsey.enclosure(*energy),
                independent_original_energy=str(expected), dephased_energy=str(diagonal))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = (json.dumps(run(), indent=2, allow_nan=False)+"\n").encode()
    output = measure.HERE / "remote-fringe.json"
    if args.verify:
        if payload != output.read_bytes():
            raise SystemExit("The finite three-bank weighing differs from its receipt")
    else:
        output.write_bytes(payload)
