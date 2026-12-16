# Which exchange readings come from increasing exposure?

**The exchange reading on each half of the six-holder guide is a positive
sum of active gate derivatives. At holder 3 even the sign can reverse.**
Two preparations order every active odd rate the same way at every visit,
yet their site 3 energies have the opposite ordering. One signed variation
of the same action predicts the reversal and a later terminal rate.

[Calculation](free_lapse.py) · [Exact numerators](free_lapse.json) ·
[Direct registered evolution and derivative checks](test_free_lapse.py)

## 2a · One schedule at two resolutions

Use the [six neutral holders](neutral_balance.md) of 1235, Level 202
r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot zero,
manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups with supplied repeatable preparations.
Use three 4s, three vacancies, zero active fields and the fixed exterior.
Release before B=(23,45), alternating with A=(12,34,56). Each holder
counts its own continuing writes including waits. Label the cut four
writes after release 0. Thus −3 is one write **after** release.

Let pᵢⱼ(t) be the probability of odd exchange on ij just before its
active turn at t, measured terminally on fresh copies without earlier
reads. Retain all outcomes. From the [local transport](neutral_stress.md),

    q₁ = 2p₁₂(−1)
    q₂ = p₂₃(0) + 2p₁₂(1)
    q₃ = 2p₁₂(−3) + p₂₃(−2) − p₁₂(−1) + p₃₄(−1).

For the last line follow q from 1 at −2 to 2 at −1 and 3 at 0.
Each idle crossing adds the destination's active price and subtracts
the departure price. Each active turn preserves its own price. Reflect
the formulas for the right half. Subtract both incident prices at 0 from
each q to obtain H, using −1 for the A links. Rightward J on idle links
is left H minus right H, and zero on active links.

For a signed source at the cut, form any linear combination of these
q,J,H and collect its p coefficients w. In the [native generator](../../SPEC.md#the-local-comparison)
multiply the active exchange exposures by 1+λw. At λ=0 the product rule
gives iU†∂λU equal to π/2 times the combination, transported back to
release. The relative generator on a gate is (π/2)P for its odd projector
P. This uses only active gates of the free schedule, unlike the
[folded variation](fold_action.md). The derivative is a comparison
interpolation. No fractional turn occurs in the terminal experiment.

On the left half the negative term in q₃ cancels one unit of q₁.
More generally take q₃+γ(q₁+q₂), with γ≥0. Its weight on 12 at
−1 is 2γ−1 and all others are nonnegative. **Half weight is sharp
in this five-layer window.** The 13 active odd effects and identity
have rational rank 14 after clearing denominators by 64 and stacking
real and imaginary parts. No alternative linear coefficients or offset
can lower this threshold on the full inventory. The table lists numerators
**over 596**, including the held rate at holders 5 and 6.

| Preparation | q₃ | H₃ | J₃₄ | q₁+q₂+q₃ | p₅₆(3) |
|---|---:|---:|---:|---:|---:|
| A | 17 | 5 | −128 | 555 | 69 |
| B | 21 | 9 | 0 | 63 | 9 |

With one extra p₄₅(2) use [forward transport](three_write_profile.md) to predict

    2p₅₆(3) = q₃ − p₂₃(0) + p₄₅(0) − p₃₄(1) + p₅₆(1) − p₄₅(2).

Omitting the negative term in q₃ predicts a difference +120/596
instead of −4/596. At absolute error ε per rate the site difference
costs 10ε, resolving its sign for ε < 1/1490. The predicted minus
observed difference at the held stop costs 12ε, below the signal
for ε < 5/596. These allowances assume calibrated launches and gates.

## 1 · Why waiting longer cannot restore positive site weights

For a word w put X(w,i)=+1 on a 4 and −1 otherwise. X/√24 embeds
the sum-zero subspace of six coefficients isometrically into the twenty
words. Every swap acts there by exchanging coefficients. An adjacent odd
projector therefore has rank one along the corresponding difference.
The normalized uniform word vector Ω is orthogonal to this subspace and has no odd rate.

On the subspace let f be one sweep AB, R=(f+f†)/2, and K the projection
off the two differences within 234. K has rank three and tr R=0.
Supply the following mixtures at cut 0, using the inverse two-sweep
images as actual release inputs. The positive operators I±R and the
displayed traces ensure valid mixtures.

    149 ρ_A = 48 K + I − R
    149 ρ_B = 3(I + R) + 134 |Ω⟩⟨Ω|.

For an active odd effect E pulled to cut 0, tr(RE) is −1/4 at the
two ends and −1/2 elsewhere. Check the five gates of one sweep.
Moving by any integer number of sweeps conjugates E by powers of f,
which commute with R. Thus 149 times the A minus B rate is
48 tr(KE) on the three inner links and 48 tr(KE)−1 on the ends.

For the ends the [integer certificate](free_lapse.py) gives a Hermitian
matrix C commuting with f, with tr(CE)=11 on both end effects, and
528 K ≥ C. To check the last inequality extend both by zero on constants.
Their difference with the stated scaling kills the constant vector.
On the first five coordinate vectors, completing this line to a basis,
all ten leading minors of its realification are positive. Hence
tr(KE) ≥ 11/528 = 1/48 at every end visit. This proves the ordering
for arbitrary times. Every simultaneous set of disjoint pairs has at
most one odd outcome on these inputs, since its distinct rank-one
directions are orthogonal. Every increasing score of those flags has
the same ordering too.

Consequently no positive common gain, constant offset or nonnegative
reweighting of active exchange exposures can recover q₃ on all inputs.
Even an increasing function of all such rates fails. With wing weight γ
the A minus B difference is (−4+496γ)/596, so the same exclusion
holds for γ < 1/124 regardless of window. Between 1/124 and 1/2
this argument leaves longer windows open. This allows signed
responses, changed instruments and history-dependent measurements.
Coarsening changes which source variation works while the bare price
stays fixed. It gives no running coupling, physical clock conversion,
transverse stress or absolute energy calibration.

From RER run
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.free_lapse`.
