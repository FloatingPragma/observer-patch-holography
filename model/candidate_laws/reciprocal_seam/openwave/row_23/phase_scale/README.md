# Can a charge hide an interaction in phase alone?

**[Can two charge prices predict the half point?](../charge_clock/README.md)** After one opening at 9–37 two charge prices predict where the change in field work falls to half its marked value. The crossing lies between 0.030 and 0.032 per record even when only even waits are sampled. Keeping the location record removes the change. This clock depends on the charges and the terminal return. An intrinsic change of strength remains open.

**A signed electric reading detects a change that preserves every line count.** At 13 continuing records on the forward launch, 52–56 measure +.079761 when both charges move, relative to neither. The [work-preserving phase switch](../closed_price/README.md) gives +.106491. Changing only the sign of exactly two quanta gives +.068185. This second control even passes every vacuum and odd-sector comparison.

**A stronger result uses 27 signed readings on one mixed probe for each charge word.** On this chart their exact values force the free rotation on every radiation input, including many quanta and coherent superpositions, under the stated conservation and address hypotheses. The comparison permits arbitrary occupation-dependent phases and unread records. No extra change in strength or onset appears. A one-step comparison at the receiver distinguishes both controls without a source reset or an incident line.

[Record](result.json) · [Calculation](study.py) · [Independent checks](test_phase.py) · [Row](../../solutions/row_23.md)

Use observer 0’s Level 1 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolment is archived. These are simulated follow-ups. Use [c1–c6](../../../SPEC.md), fixed zero magnetic centre and continuing local records. The direct signed comparison and the stronger inference use different preparations.

## Test the phase on the ordinary release

Use the [two openings](../../row_04/two_returns/README.md) 5–21 and 14–32 in both orientations, with transverse vacuum. No pulse, reset, timing command or further strict service intervenes between release and the appointed reading. The timing choice is external and withheld from the process. Each contact reports whether its lower moved. Each of 00, 10, 01 and 11 contributes one quarter. Compare the signed mean electric reading at 52–56 in thirds for each report, subtracting 00. Thus a choice to record all locations permanently would give the same test. This measures coherence of the radiation within a word. Interference *between* charge words needs the [separate return](../../row_04/receiver_first/README.md).

Use the [sharp pulse pilots](../private_transfer/README.md) a,b and the [local clock](../local_threshold/README.md) Rⱼ = exp(−iθⱼ) before looking at the delayed means. For word xy and orientation s the radiation starts with coherent amplitude d = xa + s yb. Write f for the electric coefficients of seam 52–56, normalized as E = steady + Σ fⱼ(aⱼ + aⱼ†), where aⱼ here denotes mode annihilation. There is no initial write at this receiver. The steady shift cancels the initial oscillating mean. Hence

    m(n) = 2 f · Re[(Rⁿ−1)d].

The direct calculation instead propagates the signed three-unit writes in seam and face coordinates. The four-word difference m₁₁−m₁₀−m₀₁+m₀₀ vanishes. All 40 forecasts agree with the readings to 2·10⁻⁹ in the ideal replay.

Insert, on 11 only, one of two fixed changes after every free count. The first reverses sign on radiation above the price of line 13 plus the independently priced zero-payment charge preparation. This includes single lines 20–26. The second reverses sign only at total occupation two. Both commute with work and the rotation. Neither sees the chosen age. An even waiting time misses both. If σ(m) is the inserted sign on occupation list m, the oscillating part at odd age is multiplied line by line by

    gⱼ = E[σ(m) σ(m+eⱼ)],     mᵢ independent Poisson with means |dᵢ|².

This follows by pairing adjacent coefficients of the coherent launch in the electric mean. For the price switch only 24 low-price number words can cross upwards. For the second control gⱼ = 1−2 exp(−A)(A+A²/2) with A = ‖d‖². Here are readings on 11 relative to 00.

| Count | Orientation | Ordinary | Price switch | Two only |
|---|---|---:|---:|---:|
| 1 | Forward | 0 | +.004483 | −.000768 |
| 1 | Reverse | 0 | −.001567 | +.001403 |
| 2 | Both | 0 | 0 | 0 |
| 13 | Forward | +.079761 | +.106491 | +.068185 |
| 13 | Reverse | −.072386 | −.076907 | −.061031 |
| 37 | Reverse | −.036565 | +.025057 | −.030135 |

At one count neither source seam shares a face with the receiver. The controls produce an early signal there. At 13 an absolute error .002 per reported difference separates the ordinary and changed predictions for both orientations. At one count .0003 suffices. These are required precisions. No sampling precision is claimed. The comparison uses means, so unrestricted detector outliers require independent control.

## Can another hidden phase evade these examples?

Start the isolated step *after* the opening. Assume exact conservation of the [full work](../../row_13/radiation_exchange/PROOF.md), no exchange with any further energetic account, and preservation of the calibrated material word on every sharp input. The [quiet rule](../../row_04/WeakRelease.lean) supplies address preservation for the tested launches. The proof about alternative processes assumes both conditions. It does not assume a free linear, Gaussian or reversible radiation channel.

By the exact work spectrum, every transverse occupation is then preserved. Include the unread records of any channel in an isometry. On a fixed material word the most general action on a number basis is

    |m⟩ ↦ |m⟩ |ηₘ⟩,      ‖ηₘ‖ = 1.

An ordinary phase is included in η. Put rⱼ(m) = ⟨ηₘ|ηₘ₊ₑⱼ⟩. These complex numbers lie in the closed unit disk. A phase can still depend on the whole occupation list, or on which charges moved. The claim permits a different fixed input environment for each sharp word, with no extra copy of the incident radiation or the detector setting. The following test uses fresh copies for each sharp word and orientation. It assumes the same channel for the pilots and the ordinary input with that material, including its otherwise unread preparation records.

### A probe that puts weight on every occupation

At each calibrated mode use the geometric distribution (1−q)qᵐ with **q = 1/64**, independently. One implementation draws independent circular Gaussian coherent displacements with mean squared magnitude q/(1−q) on the transverse ground. Angular averaging kills off-diagonal terms. Radial integration of the Poisson probabilities gives the stated distribution. The [electric pilot basis](../../row_04/clocked_impulses/README.md) with two quadratures can supply the displacements. For example, two settings on line j separated by a calibrated pilot rotation can implement any amplitude β as i(x+Rⱼy) by setting y = Re β / sin θⱼ and x = Im β − y cos θⱼ. They use the calibrated mixer before the tested step. Do not infer the quality of the pilot rotation from the unknown process being tested. The mixer, axes and preparation quality are additional premises. No physical temperature is assumed. Keep its random commands inaccessible to the process.

For seams u,v subtract the steady readings. Write Bᵤ for the first outgoing electric operator pulled back by the channel. Take the imaginary part of ⟨Bᵤ Eᵥ⟩ by measuring half the signed derivative of the outgoing mean under an incoming exp(−ixEᵥ) kick. Take the real part by a calibrated weak pointer or the mixed derivative of two coherent controlled electric pulses. Use separate copies and retain both signs. This is a comparison of two successive local records. In an isometric implementation T the mixed derivative at zero of ⟨T† exp(it Eᵤ) T exp(ix Eᵥ)⟩ gives minus the ordered moment.

For each j write p(m) = (1−q)²⁶ q^{Σmᵢ} and

    ρⱼ = Σₘ (1−q)(mⱼ+1)p(m) rⱼ(m).

These are convex means. In the ordered moment the two directions on each adjacent number pair have weights (mⱼ+1)p(m) and q times that weight, multiplying conjugate phases. Hence, with Mᵤᵥ,ⱼ = fᵤⱼ fᵥⱼ,

    kickᵤᵥ = Mᵤᵥ · Im ρ,
    scaled realᵤᵥ = (1−q)/(1+q) Re ⟨Bᵤ Eᵥ⟩ = Mᵤᵥ · Re ρ.

On vacuum the same formula holds with q = 0 and only rⱼ(0) tested. The two-only control is invisible to that calibration.

### How the 27 numbers force every phase

Choose 25 separated pairs with receiving seams 52–56 or 24–62. The pairs were selected for rank on the known chart. No pair shares a face. Use the kick on each, then the local kick and local real part at 52–56. For the registered one-count step the kick is −3 Kᵤᵥ with K = C A⁻¹ Cᵀ from face boundary C and areas A. Thus the first 25 are zero. The local kick is −5.1. The raw local real part on the mixture is 4.180615636, or 4.051981309 after scaling.

The first 25 rows of M have rank 25. The local row gives 26. Indeed the corresponding columns of entries of K through K²⁶ have these ranks modulo 1,000,003. By spectral resolution those columns are linear combinations of the columns of M. This checks the exact rank without a floating-point cutoff. The null vector before adding the local row is Im R. Positivity of cos θ follows from the area bound k ≤ 9.

Set wⱼ = fⱼ²/cos θⱼ, all positive. Solve Mᵀc = w sin θ, with componentwise products and the 26 kick rows. Using just one scaled real part at the receiver form

    L = Σ wⱼ − scaled real + c · kick
      = Σ wⱼ [1−Re(conjugate(Rⱼ) ρⱼ)] ≥ 0.

The measured premise is L = 0 on each word. The replay computes the signed terms from the charged-sector field step, with loss **0**. The changed phase laws on 11 give **12.351386** and **7.321716**. Here the replay computes the response to each control by differencing adjacent occupation phases with the geometric weights above. The step control again has only 24 low-price words. For the two-only change, occupations totaling one or two contribute the deficit, and every line has the same weight by symmetry. Divide the raw real part by (1+q)/(1−q) before forming the score.

The last equality is also half the weighted sum of squared distances ‖ηₘ₊ₑⱼ−Rⱼηₘ‖² over every line and occupation with the positive weights above. Exact equality forces every such distance to vanish. Inducting from the vacuum gives ηₘ = (∏ Rⱼ^{mⱼ})η₀. Thus the radiation has the same rotation regardless of address. Unobserved marks and matter phases independent of radiation can remain. No finite precision certifies exact equality on arbitrarily rare inputs.

### What precision buys on the actual launches

With each kick and scaled real part within 10⁻⁸ of its prediction, exact probe weights and coefficients, Σ|c| < 3.332 gives L ≤ 4.332·10⁻⁸. In particular every averaged ρⱼ lies within .00712 of Rⱼ since min w > .00171. The ordinary coherent launch of any word has independent Poisson occupation probabilities P with λⱼ = |dⱼ|² < q. Thus

    P(m) ≤ (1−q)⁻²⁷ (1−q)(mⱼ+1)p(m).

Write ζₘ = ηₘ divided by the predicted product of rotations. The total weighted squared change of ζ on adjacent number words, now under P, is at most 2L/(1−q)²⁷. Cauchy bounds the possible signed electric error on a single count by 2√(A · 2L/(1−q)²⁷) < **.000196**, since A < .072 and fⱼ²/wⱼ ≤ 1.

Moreover the squared overlap of the output radiation with its predicted coherent vector is ‖E_P ζ‖². Its complement is the variance of ζ, at most Σ λⱼ E_P‖ζₘ₊ₑⱼ−ζₘ‖². To see this, approximate each Poisson count by the sum of N independent Bernoulli variables of mean λⱼ/N. Successive conditioning bounds the variance by the sum of the conditional variances for each variable with the others fixed. Each term gives the squared change times (λⱼ/N)(1−λⱼ/N). Take N to infinity using bounded ζ. As max λⱼ/wⱼ < 6, the missed probability is below **8·10⁻⁷** on these releases. This is a one-step bound on a specified preparation. It does not supply the much tighter calibration for the [rare line comparison](../closed_price/README.md#compare-at-release-and-before-either-source-resets) on different incident inputs.

## Can locality remove the mixed preparation?

**Yes with an operator premise.** The alternative proof needs only vacuum readings on one sharp word and some additional exact one-count locality identities. For a fixed starting orientation let S = 52–56 and take the two remote seams T = 24–62 and V = 49–51. Require [B_S,Eᵤ] = 0 for u = T,V on all finite number vectors of that word. This means no change of the outgoing mean under any incoming electric kick there, on arbitrary superpositions. These identities hold on the [declared field step](../../../SPEC.md#electric-seams) because no tested pair shares a face. A single test on vacuum would not establish them.

For occupation m the matrix element raising twice in mode j is a nonzero square-root factor times

    f_Sj f_uj [conjugate(rⱼ(m+eⱼ)) − conjugate(rⱼ(m))].

For distinct i,j the element raising once on each gives, up to conjugation and the common square-root factor,

    f_Si f_uj [rᵢ(m+eⱼ)−rᵢ(m)] + f_Sj f_ui [rⱼ(m+eᵢ)−rⱼ(m)].

The two rows u = T,V are independent for every pair. To check exactly, the [two modular factorizations](../../row_13/radiation_exchange/PROOF.md) supply permutations on the 52 signed work roots of cycle types 52 and (2,25,25). They preserve opposite pairs. On 26 pairs these induce a transitive cycle and a 25-cycle fixing one label. Hence every ordered pair of distinct labels can be sent to every other. The 26 simple positive eigenvalues k of K correspond bijectively by 4k−k²/9 to the squared work roots. Field automorphisms therefore permute the respective one-dimensional eigenspaces of the rational K doubly transitively. Eigenvector normalization does not affect zeros of components or minors. The S row is nonzero on the circulation space because C_S is nonzero, so every component is nonzero. The T,V rows have rank two there since their rows of C are independent. One nonzero two-column minor forces them all nonzero. Multiplication by the nonzero line normalization preserves rank. The smallest two-row singular value in the displayed equations exceeds .0012 numerically.

All the differences vanish. Thus every rⱼ(m) already equals rⱼ(0). Exact vacuum calibration now suffices on this word. One may transfer the conclusion between different words in the same orientation if the outgoing B_S is also unaffected by each full source exchange at input, on all states. The full exchange maps one word to another by a fixed link translation. Conjugating a linear electric observable by that translation changes only its constant term. The linear coefficients at S must therefore agree between the two words. Since every f_Sj is nonzero, they fix every rⱼ(m) on the next word as well. Both source exchanges are outside the one-count response of S in the registered process. This proof substitutes exact locality for a probe preparation. The quantitative mixed-probe result does not require this substitution.

## Scope and replay

The new comparison is sensitive to occupation-dependent dispersion on a dynamically prepared charged source. The two phase changes are deliberately supplied controls. Their onset and parity are chosen. The actual ordinary phase readings follow from the field rotation, without a new coupling. An intrinsic change and its onset from a lightest responsive charge remain open. Changing the work account or allowing other material histories can invalidate the implication.

From the research root

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.phase_scale
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase"
~~~

Omit `--mounted` for the deposited chart. Add `--write` to regenerate. Divide integer readings, coefficients and error budgets by `unit`. Indices in `checks` use the archived zero-based seam order. The two controls always list the price switch first and two-only switch second. The ordinary means use word order 00, 10, 01, 11. Each mixed difference uses all four reports.
