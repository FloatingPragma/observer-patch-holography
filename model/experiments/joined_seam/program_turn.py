"""Exact complete-return programme turns from the joined seam exchange."""

import json

import sympy as sp

from model.experiments.joined_seam.current_epoch import exact, oriented_cell_frames


SIZE = 5
X = sp.Symbol("x", nonnegative=True)


def bank_survival(x, steps):
    """Return probability through a prefix, from a maximally mixed code."""
    if not steps:
        return sp.Integer(1)
    return (steps * x**(steps-1) + (SIZE-steps) * x**steps) / SIZE


def one_bank(phases, cosine):
    """Matched-stock return amplitudes in the orthonormal programme basis."""
    total = sp.prod(phases)
    return sp.diag(*(cosine**4 * phase / total for phase in phases))


def single_word():
    c = sp.sqrt(2) / 2
    z = (1 + sp.I) / sp.sqrt(2)
    # Physical exposures π/2 and 3π/2 give these half-angle factors,
    # representing the same swap unitaries as signed ±π/2.
    first = [z, z, z, 1 / z, z]
    second = [z, 1 / z, 1 / z, 1 / z, 1 / z]
    success = (one_bank(second, c) * one_bank(first, c)).applyfunc(sp.simplify)
    unitary = (success / c**8).applyfunc(sp.simplify)
    assert unitary == sp.diag(sp.I, 1, 1, -sp.I, 1)
    assert unitary.det() == 1

    # Independent construction of the success leaf from the actual
    # native two-stock half-swap and the returned programme projector.
    swap = sp.zeros(SIZE**2)
    for a in range(SIZE):
        for b in range(SIZE):
            swap[b*SIZE+a, a*SIZE+b] = 1

    def returned(phase, anchor):
        pulse = (c * sp.eye(SIZE**2) + (phase-c) * swap) / phase
        slots = [k*SIZE+anchor for k in range(SIZE)]
        success_leaf = pulse.extract(slots, slots)
        outcomes = [pulse.extract([k*SIZE+output for k in range(SIZE)], slots) for output in range(SIZE)]
        total_effect = sum((k.H * k for k in outcomes), sp.zeros(SIZE))
        assert (total_effect - sp.eye(SIZE)).applyfunc(sp.simplify).is_zero_matrix
        return success_leaf

    direct = sp.eye(SIZE)
    for phases in (first, second):
        for anchor, phase in enumerate(phases):
            direct = returned(phase, anchor) * direct
    assert (direct - success).applyfunc(sp.simplify).is_zero_matrix
    idle = (one_bank([1/z]*SIZE, c) * one_bank([z]*SIZE, c)).applyfunc(sp.simplify)
    raw_reads = {}
    for name, operation in (("armed", direct), ("idle", idle)):
        a, b = operation[0, 0], operation[3, 3]
        rays = ((a+b)/2, (a-b)/2)
        raw_reads[name] = [sp.simplify(component * sp.conjugate(component)) for component in rays]

    misses = []
    previous = sp.Integer(1)
    for bank in range(2):
        for step in range(1, SIZE+1):
            remaining = sp.Rational(1, 16)**bank * bank_survival(sp.Rational(1, 2), step)
            misses.append(str(previous - remaining))
            previous = remaining
    assert previous == sp.Rational(1, 256) and sum(map(sp.sympify, misses)) + previous == 1
    assert raw_reads == {"armed": [0, previous], "idle": [previous, 0]}
    assert sp.Rational(1, 2)**10 == sp.Rational(1, 1024)
    return {
        "signed_exposures_in_pi_units": ["1/2" if phase == z else "-1/2" for phase in (*first, *second)],
        "contact_exposures_in_pi_units": ["1/2" if phase == z else "3/2" for phase in (*first, *second)],
        "total_exposure_in_pi_units": 10,
        "first_refusal_probabilities_from_held_code_reference": misses,
        "code_success_probability_for_any_input": str(previous),
        "vacancy_success_probability": "1/1024",
        "successful_code_determinant": str(unitary.det()),
        "success_conditioned_colour_weak_return_and_swap": {
            name: [str(p/previous) for p in weights] for name, weights in raw_reads.items()
        },
        "raw_colour_weak_return_and_swap": {
            name: list(map(str, weights)) for name, weights in raw_reads.items()
        },
    }


def oriented_bank_rank():
    frame, conjugate = oriented_cell_frames()
    first = exact(frame.T) * exact(frame)
    second = exact(conjugate.T) * exact(conjugate)
    first = first.scalarmul(first.domain.one / first.to_list()[0][0]).to_Matrix()
    second = second.scalarmul(second.domain.one / second.to_list()[0][0]).to_Matrix()
    # Circular colour stock overlap is ((1+n·m)/2)^2. The weak spinor
    # stock overlap is (1+w·w')/2. Their blocks are orthogonal.
    gram = exact(first.applyfunc(lambda g: sp.expand((1+g)**2/4))
                 + second.applyfunc(lambda g: (1+g)/2))
    rank = gram.rank()
    centre_free = (gram - exact(sp.Rational(5, 6) * sp.ones(12))).rank()
    assert rank == 12 and centre_free == 11

    # An expanded programme menu using a coherent colour-weak anchor
    # gives a cross-sector tangent visible on the same held reference.
    mixed_anchor = sp.zeros(SIZE)
    mixed_anchor[0, 0] = mixed_anchor[3, 3] = sp.Rational(1, 2)
    mixed_anchor[0, 3] = mixed_anchor[3, 0] = sp.Rational(1, 2)
    expanded = mixed_anchor - sp.diag(1, 0, 0, 0, 0)
    assert expanded[0, 3] == sp.Rational(1, 2)
    return {"booked_programme_rank": rank, "relative_centre_removed_rank": centre_free,
            "mixed_anchor_off_block_entry_if_admitted": str(expanded[0, 3])}


def mixed_custody_group_read():
    # Four diagonal trace-balanced turns at θ=2π/5. The fifth code
    # component gets -4θ, the others each get θ.
    turns = [1, 1, 1, 1, -4]
    assert sum(turns) == 0 and all(k % 5 == 1 for k in turns)
    # Each side gets two banks per turn. On one-load total custody
    # one side is occupied and the other empty, in either branch.
    survival = [sp.Integer(1)]
    for bank in range(16):
        # The active chamber receives two banks, then the held chamber
        # receives the balanced identity word's two banks.
        complete_a = 2 * (bank // 4) + min(bank % 4, 2)
        complete_b = bank - complete_a
        occupied_a = X**(4*complete_a+5*complete_b)
        occupied_b = X**(5*complete_a+4*complete_b)
        acting_on_a = bank % 4 < 2
        for step in range(1, 6):
            one_ratio = bank_survival(X, step)
            vacuum_ratio = X**step
            a, b = (one_ratio, vacuum_ratio) if acting_on_a else (vacuum_ratio, one_ratio)
            survival.append((occupied_a*a + occupied_b*b)/2)
    assert survival[-1] == X**72
    refused = [sp.factor_terms(a-b) for a, b in zip(survival, survival[1:])]
    assert sp.expand(sum(refused) + survival[-1]) == 1
    # x = cos²(π/5) is also the return probability of the lifted
    # fifth-root scalar against held vacuum. The project's fixed-one
    # instrument instead sees the scalar as identity.
    x_for_fifth_root = (3 + sp.sqrt(5)) / 8
    sine = sp.sqrt(10 + 2 * sp.sqrt(5)) / 4
    return {
        "same_total_load_and_charge": True,
        "exposure_across_four_paired_words_in_pi_units": 80,
        "x": str(x_for_fifth_root),
        "first_refusal_weights_in_x": list(map(str, refused)),
        "joint_completion_weight_in_x": "x**72",
        "mixed_active_load_conditional_return_and_complement_in_x": ["x", "1-x"],
        "mixed_active_load_conditional_signed_phase_pair": [str((1+sine)/2), str((1-sine)/2)],
        "fixed_active_load_conditional_return_and_complement_in_x": ["1", "0"],
        "unbalanced_vacuum_control_success_in_x": ["x**8", "x**10"],
    }


def run():
    return {
        "one_word_exact_outcomes": single_word(),
        "twelve_rank_check_on_declared_oriented_banks": oriented_bank_rank(),
        "global_phase_on_matched_dual_rail_programme": mixed_custody_group_read(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
