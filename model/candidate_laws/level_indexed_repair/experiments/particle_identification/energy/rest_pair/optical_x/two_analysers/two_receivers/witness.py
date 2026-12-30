"""Compare the two received answers with a single qubit sent before either choice.

At a fixed pair of crossed axes each joint conclusive outcome is impossible
on two different opposite pole preparations. Their probabilities on an
independent calibration setting differ. In a qubit, a nonzero positive effect
has at most a one-dimensional kernel. It cannot be zero on both density
operators. This proof needs one prepared density operator per pole,
independent of the later settings, with no other preparation-dependent input
to the apparatus. The single-receiver calibrations must hold with both
receivers active. A sender sharing a hidden variable with the receivers could
invalidate that inference from the averaged pole tables.

The fixed-setting test uses the eight original source choices directly.
Seven of them give different joint answers to a single pair of questions.
For seven equiprobable preparations and a fixed qubit POVM, the sum of the
correct answer probabilities is at most sum_i tr(E_i) = 2. The bound also
holds with shared randomness independent of the chosen input: condition on
the random value before applying the bound. Even with prior entanglement,
one transmitted qubit gives at most 4/7, as shown below. Additional signals
carrying the choice change the test. Losses are an outcome in both tests.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


POLAR = Path(__file__).resolve().parents[5] / "photon/polarization"
VOTE = run_path(str(POLAR / "flight_analyser/complementary/passive/late_axes/read.py"))
SOURCES, SETTINGS = VOTE["MASKS"], VOTE["PAIRS"]
AXES = SETTINGS[::2]


def routed_qubit(pole, axis, sign):
    """Send a pole qubit at random to one station; read a Pauli axis there."""
    if pole in (axis, 15 ^ axis):
        born = Fraction(sign == (1 if pole == axis else -1))
    else:
        born = Fraction(1, 2)
    return born / 2


def shared_bit(pole, a, b):
    """The source and receivers share three fair signs before a pole is chosen.

    The source transmits its desired sign times its axis key. Each receiver
    multiplies the transmitted bit by its own axis key and keeps the answer
    with probability one half. This control is for the six pooled preparations.
    """
    axis = pole if pole in AXES else 15 ^ pole
    sign = 1 if pole == axis else -1
    joint = Counter()
    for key in product((-1, 1), repeat=3):
        bit = sign * key[AXES.index(axis)]
        for left, right in product((0, 1), repeat=2):
            joint[
                left * bit * key[AXES.index(a)], right * bit * key[AXES.index(b)]
            ] += 1
    assert joint.total() == 32
    return joint


def entanglement_assisted_capacity():
    """One qubit Q crosses the cut; B is any input-independent receiver resource.

    Before decoding, every rho_i(QB) has the same B marginal tau, by
    no-signalling. With Z = diag(1,-1) acting on Q, positivity gives
    rho_i <= rho_i + Z rho_i Z = 2 diag_Q(rho_i) <= 2 I_Q tensor tau:
    each diagonal block is positive and their sum is tau. Thus the sum of
    the correct-response probabilities is bounded by tr(2 I_Q tensor tau)=4
    for a single joint POVM, even allowing the two receivers to act together.
    Four Bell messages saturate this sum. Use real, unnormalized amplitudes
    in computational basis order to check that control with integer arithmetic.
    """
    bells = ((1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0))
    for i, a in enumerate(bells):
        for j, b in enumerate(bells):
            assert sum(x * y for x, y in zip(a, b, strict=True)) == 2 * (i == j)
        assert (a[0] ** 2 + a[2] ** 2, a[1] ** 2 + a[3] ** 2) == (1, 1)
        assert a[0] * a[1] + a[2] * a[3] == 0
    return len(bells)


def audit(results):
    """One sense and mounting, keyed by (physical source, left pair, right pair).

    Each value consists of the two raw responses from the booked tickets,
    including zeros. The complementary query signs are changed only here.
    """
    choices = (0, *SETTINGS)
    assert set(results) == set(product(SOURCES, choices, choices))
    for (s, x, y), pair in results.items():
        # A classical four-bit record reaching both settings supplies a control.
        assert tuple(pair) == tuple(VOTE["local_answer"]((s | p) << 3) for p in (x, y))

    physical_crossed = [
        pair for (_, x, y), pair in results.items() if x and y and y not in (x, 15 ^ x)
    ]
    assert len(physical_crossed) == 192
    assert sum(all(pair) for pair in physical_crossed) == 48
    tables = {}
    for pole, a, b in product(SETTINGS, AXES, AXES):
        pool = [s for s in SOURCES if VOTE["majority"](s, pole)]
        assert len(pool) == 4
        joint = Counter()
        for s, x, y in product(pool, (a, 15 ^ a), (b, 15 ^ b)):
            left, right = results[s, x, y]
            joint[left if x == a else -left, right if y == b else -right] += 1
        assert joint.total() == 16
        for i, axis in enumerate((a, b)):
            for sign in (-1, 1):
                hits = sum(count for pair, count in joint.items() if pair[i] == sign)
                assert Fraction(hits, 16) == routed_qubit(pole, axis, sign)
        # Even the full pooled joint table admits a one-bit message if the
        # preparation device and both receivers have this extra common memory.
        assert shared_bit(pole, a, b) == joint + joint
        tables[pole, a, b] = sum(
            n for (left, right), n in joint.items() if left and right
        )
    assert set(tables.values()) == {4}
    crossed = [hits for (_, a, b), hits in tables.items() if a != b]

    # These seven source labels and the two settings are fixed, regardless of
    # which answer the remaining source gives. No selection uses an outcome.
    seven = (1, 2, 4, 8, 14, 13, 11)
    pairs = [tuple(results[s, 3, 5]) for s in seven]
    assert pairs == [(1, 1), (1, 0), (0, 1), (0, 0), (-1, -1), (-1, 0), (0, -1)]
    assert len(set(pairs)) == 7 and tuple(results[7, 3, 5]) == (0, 0)
    # Each of the seven distinguishable labels can be encoded as a classical
    # symbol. A qubit saturates the 2/7 ceiling by representing just two of
    # the source labels by orthogonal states and always guessing one of them.
    return {
        "physical_settings_per_sense": len(results),
        "crossed_physical_shots": len(physical_crossed),
        "crossed_physical_coincidences": sum(all(pair) for pair in physical_crossed),
        "crossed_pole_panels": len(crossed),
        "crossed_enrollments": 16 * len(crossed),
        "crossed_coincidences": sum(crossed),
        "coincidences_per_pole_panel": [4, 16],
        "routed_qubit_coincidences": 0,
        "pooled_tables_matching_shared_bit": len(tables),
        "fixed_setting_correct": [len(set(pairs)), len(seven)],
        "qubit_success_upper_bound": [2, 7],
        "qubit_mean_error_lower_bound": [5, 7],
        "assisted_qubit_success_upper_bound": [entanglement_assisted_capacity(), 7],
    }
