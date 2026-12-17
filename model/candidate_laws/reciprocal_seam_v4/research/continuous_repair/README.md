# Can repair and motion share one interaction?

**Yes during a fixed exposure.** Keep the original two-holder write available in both directions at the same time as motion. A change in electric work can then be measured against a change of exchange sign. No link balance, new gauge counter, moving mark or three-holder pivot enters. Finishing a classical record and changing which contacts are active still require separate work measurements.

The strongest result is a [freely moving neutral quartet](QUARTET.md). On a 456-site path it retains a joint size and colour-sign probability above .996 at any chosen stop. The [ordinary strict pair](OPENING.md) fares worse. Both its opening probability and its later identification depend on the other active contacts. The [three-group tests](GROUPS.md) separate phase drift from loss of the prepared signal and expose a colour limitation on the actual seeds.

The [follow-up on the same interaction](../free_records/README.md) releases a sharp quartet on every Level 1 gateway, tests the companion and the scale response, and shows why [an electrically neutral cut can still bind](../free_records/BREAKUP.md).

[Plan and earlier evidence](PLAN.md) · [Executable rule](law.py) · [Local and gauge checks](test_law.py) · [Earlier fixed pivot](../pivot_static/README.md) · [Registered v4](../../SPEC.md)

## The proposed minimal change

Keep the seven original stock labels, their charges, the existing signed collar and coin, the [native write](../../../reciprocal_seam/electric.py) and the protected booked port comparison. During an exposure keep the same enrolled contacts active. For each contact define a single reversible comparison S.

1. For a load difference of one exchange the entire stocks with the original electric update, preserving the collar.
2. Let d denote a double next to a vacancy on a blank collar, in either order, with either initial signed electric reading. Let Wd denote its entire strict output, including the link changes, the signed collar and the private coin. Exchange d and Wd.
3. Fix the orthogonal complement. In particular a generic pair of singles cannot turn into a double without its matching collar and coherent projection.

For disjoint pairs of orthogonal alternatives u and v in that description, I−S is the sum of |u−v⟩⟨u−v|. The strict outputs are orthogonal for distinct input orientations because the signed collars differ. At fixed orientation, distinct initial readings give distinct outputs by the signed shift. The two coin terms have the same amplitude at each label order. Starting blank, the coin remains in the plus combination whenever present, so the implementation compresses that one known factor and retains the sign. On changing the orientation convention of an edge, reverse the link and the collar and change the phase of the written collar by −1 to account for the alternating weak labels. The tests check this convention and the original four amplitudes.

During the free interval use

    H = D + K,       D = Σ f²/108,       K = g Σ (I−S),       g = π/4.

These coefficients are inherited from the [registered exposure](../../SPEC.md#the-local-comparison). One isolated equal-price term gives (I+iS)/(1+i) after one interval and S after two. The same rule applies to a reversible strict column and a vacancy transfer. The exchange is the unique self-adjoint involution exchanging each specified pair exactly and acting as identity on its remaining orthogonal complement. This is a minimality statement in that class. The choice to expose all terms together is a hypothesis.

This changes when and how a completed repair occurs. The reference mandates the strict output in one primary service. Here the native write becomes the coupling and its adjoint can act again. Only a terminal report becomes an immutable journal entry. A committed record is never erased by the adjoint. Changing an interaction into a record during exposure would change the experiment.

## What can be measured

On separate copies, each pair compares its signed electric readings, or uses a coherent idle versus S comparison to read the minus frequency. D uses one square per link and K is 2g times the sum of these minus frequencies. A joint simultaneous reading of noncommuting contacts is unnecessary. The calculation predicts probabilities for a supplied calibrated detector. The archive supplies the contacts. The work scale is the inherited phase convention. Its absolute physical unit has not been derived.

Conservation of H follows from the same fixed generator throughout. The individual D and K readings vary and give a test of that account. A change of contact set, copying outcomes and resetting the apparatus are outside that proof. Overlapping generators generally do not commute. Exact exponentiation on a finite graph supplies no construction with a strict propagation front or proof of asynchronous journal confluence. Matched local exposures from a common release are an experimental assumption. Neither the matrix exponential nor a scheduler count derives a universal time.

## Gauge forcing is a condition on the same service

The [one-cell comparison](../../GAUGE.md) remains available with its original five levels, twelve generators, all 66 brackets, 60 proper maps and 120 signed lifts. The strict term preserves the sum of Y = (0,2,2,2,−3,−3,−6), since the double and its two weak labels both total −6. The tie permutes the summands, and D is diagonal. The [returned-stock bound](../pivot_current/README.md#why-the-original-current-survives) therefore applies when the remaining auxiliaries have input-independent initial and final block charge and the correlated reference is held outside. The reversible maps on that one stock preserve the two blocks. Modulo common phase the upper bound is 3²+2²−1 = 12, attained by the booked menu. This preserves the finite Lie-type result su(3) ⊕ su(2) ⊕ u(1) with its original hypotheses.

On the single and vacancy sector the strict term vanishes identically. The two-column matrix, held electric phases and detector match the registered one-contact delivery exactly. The [test](test_law.py) compares all five complex columns and replays 904,320 probabilities. Raw and corrected arms together resolve rank 12 without a filter. The [supplied filter](../../delivery.json) recovers the original table times .997188556 per launch. The refusal and absence fractions are .002228307 and .000583136. Copying the input first reduces the joint rank to six. This evidence concerns the protected service only. It gives no completeness theorem for extra timed controls, accepted federation histories or the physical global group.

## Reproduce

From the research repository root use the following commands. Omit `--mounted` for deposited data. The camera command rebuilds both complete finite trees, including the original colour assignments.

    m=model.candidate_laws.reciprocal_seam_v4.research.continuous_repair
    for name in release camera ordered quartet flight
    do
        .venv/bin/python -B -W error -m "$m.$name" --mounted
    done
    .venv/bin/python -B -W error -m "$m.independent"
    .venv/bin/python -B -W error -m "$m.line"
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/continuous_repair/Bound.lean)

These are exploratory comparisons. No test here replaces [the active reference](../../../reciprocal_seam_v5/README.md), changes an OpenWave grade or establishes particle identity in the archived universe.
