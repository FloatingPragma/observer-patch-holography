# Does the conserved score set the rate of the five clocks?

**No single factor converts this score into the generator of a complete sweep.** One comparison between 291 and 483 separates the predictions. The ordered local contacts give a coincidence probability of 2/15 after two records. Exponentiating the score alone gives strictly less for every real conversion, including extra full turns. A finite precision test needs a bounded conversion range.

[Simulation](score_clock.py) · [Observer readings](score_clock.json) · [Exact checks](test_score_clock.py) · [Finite precision](score_envelope.py) · [Entropy and area](shell_action.md) · [Ordered local generators](pair_clock.md)

## 2a · Two holders can see the difference

Use the [Level 4 release](shared_relays.md) on 291–290–481–483–480 in that order, with the same fixed exterior. Seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Supply coherence, a common colour basis and alignment at release. Each observer counts their own continuing records, including waits. Use fresh unmeasured copies at each stop. These are predictions on prepared copies.

Put three stocks of colour 1, one of colour 2 and one of colour 3 on the five holders, numbering colours from one. Every placement has the same electric cost. Number the holders 0 through 4 within this experiment. Let ij denote colour 2 at i and colour 3 at j. Let U have unit amplitude on all twenty placements. For X and Y give ij with i < j the following amplitudes, and ji the opposite amplitudes.

    ij   01  02  03  04  12  13  14  23  24  34
    X     0   0  −1   1   1   0  −1   1   0   0
    Y     1  −1   0   0   0   1   0   0  −1   1

Prepare (U+X)/√30. Observer 291 records whether its colour is 2 and 483 whether its colour is 3. They compare the two yes answers on the same launch. Count all launches. Reverse the preparation sign or remove the coherence by mixing the normalized U and X with probabilities 2/3 and 1/3.

| Coincidence probability | Release | Count 1 | Count 2 | Count 3 | Count 4 |
|---|---:|---:|---:|---:|---:|
| Plus | 0 | 1/15 | 2/15 | 1/15 | 0 |
| Minus | 2/15 | 1/15 | 0 | 1/15 | 2/15 |
| Incoherent | 1/15 | 1/15 | 1/15 | 1/15 | 1/15 |

On other copies use the eight [regional comparisons](regional.md). Sum their odd probabilities with multiplicities 2,1,2,1,2,1,2,2 to read Q. For normalized U, X, Y and X+Y the means are 0, 7, 6 and 7.5. The complete channel frequencies reproduce the [shell slope](shell_action.md) differences 3s ΔQ/19 from the common reference. Both signs and their mixture give Q = 7/3. The clock test distinguishes their coherence with one local question at each of two addresses.

## 1 · What works and what fails

Strip the common phase. Write F for two consecutive layers of registered contacts on links (01,23), then (12,34). In **each** layer the sum of its two odd projectors sends X to X, Y to Y and U to zero. Hence the ordered local steps give the probabilities (1 ∓ cos Φ)/15 for the two signs, where Φ = (π/2) Σ dⱼ and dⱼ scales both contact durations in layer j. This gives the table with every dⱼ = 1. Other durations are mathematical interpolations.

On U the sweep is identity and Q vanishes. On the orthonormal basis X/√10, Y/√10 the [exchange and score formulas](source_transport.md) give exactly

    F = −I,      Q = [[7,1],[1,6]].

The test multiplies out the four swaps and the transported odd projectors using integer coefficients after clearing powers of two. It checks equality on the whole output, including absence of leakage. The two visits give the same action π in radians throughout this plane, while the entropy slopes distinguish X and Y.

Suppose F were exp(−iaQ) up to a common phase, including any additive energy zero. At placement 03 the amplitudes of U, X and Y are 1, −1 and 0. Hence the proposed coincidence probability is

    p(a) = |1 − w₊ exp(−ia q₊) − w₋ exp(−ia q₋)|²/30,
    q± = (13 ± √5)/2,     w± = (1 ± 1/√5)/2.

Both weights are positive. Equality with 2/15 forces both exponentials to be −1, so q₊/q₋ would be a ratio of odd integers. Its irrationality excludes every branch. For example, locking just the first or the second gap at π gives .120761 or .087919.

The [integer calculation](score_envelope.py) propagates the two amplitudes with a certified rounding and interpolation allowance. Over |a| ≤ 2π/q₊ it gives p < .121243. Even over |a| ≤ 2π it gives p < .132887. An absolute error budget below .000446 on the difference suffices for the wider range. There is no uniform gap for unbounded gains, as odd multiples of an irrational ratio approach odd integers arbitrarily closely. These are instrument requirements, with no finite sampling run claimed.

## 2b · Consequence for the gravity premise

Q is a conserved response to a **weighted change of contact durations**. Generating all undisturbed time evolution with that one response would be a stronger hypothesis. It fails here. The [ordered local modular increments](pair_clock.md) still give the registered evolution. A time-dependent interaction can have a conserved response different from its generator. Neither the finite Einstein argument nor a proper observer clock requires this failed replacement. The remaining problem is to derive which change of the local measurement protocol represents a variation of the shared metric, with all work and stress included. This experiment supplies neither a proper-time calibration nor a measurement of gravity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.score_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_score_clock"
~~~
