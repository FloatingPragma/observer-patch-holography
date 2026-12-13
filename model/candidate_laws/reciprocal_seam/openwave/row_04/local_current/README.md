# Can one contact count a trapped quantum?

**[Can one final reading test for one quantum?](../terminal_line/README.md)** At 26 Level 202 openings each pair takes one final electric reading per fresh copy. With eleven possible stopping times the simulated lower bound for one quantum on that line is 91.03% given a corrected release, at simultaneous 99% confidence. The release succeeds about 0.22% to 0.29% of the time. With an early address record the upper bound is 68.50%. This comparison needs a calibrated rotation and a steady reference. It allows any number of extra quanta in other lines.

**Yes, with a supplied detector.** Two holders couple a single oscillator to their shared electric reading five times. The oscillator receives exactly the oscillating part at the start of its window. All stationary offsets cancel. Four successive contacts cannot do this in the specified class. The detector changes what remains in the field.

On 26 Level 202 contacts, a calibrated release gives **94.36% to 98.70%** probability of one quantum on that line, conditional on a flag that occurs on **0.218% to 0.291%** of attempts. With a permanent early location record the conditional probability is at most 2.42%. These are calculated follow-ups. The archive identifies openings and writes. It contains no quantum counts.

[Design and pilot history](DESIGN.md) · [Calculation](capture.py) · [Receipts](result.json) · [Independent checks](test_current.py) · [Where does the work go?](CURRENT.md) · [Scalar checks in Lean](Current.lean)

## What to compare

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Of the [1,189 registered pairs](../confined_birth/README.md), take every strict opening on a common seam. Of 26, fourteen wrote and twelve recorded zero. Preserve all 41 assignments of the other sharp rim outcomes across these patches.

1. On fresh copies use the [ordinary coherent opening and phase convention](../confined_birth/README.md). Keep either collar, set the initial electric and magnetic change reference to zero with no extra stationary phase, and supply the transverse ground on the completed spherical chart (c4 and c5). Keep no distinguishing record of this opening. Read the other simultaneous writes sharply. Compare an ordinary sharp opening alone and a control with a lasting copy of the selected address.
2. After one c2 comparison apply the [c1 inverse](../passive_origin/README.md). Either leave the moved word unchanged or first turn it by +1/12 radian, the phase from the sharp bill. Count the original-address two-single outcome as success. Include blank and the opposite address in the attempt denominator. The two singles remain quiet. Start the free wait now.
3. Match continuing counts of the holders on their c3 and c6 clocks. Couple only at the receiver window after 0, 1, 13, 150 or 1,024 comparisons. Count exactly one quantum on this *one* recovered line. Other modes are unrestricted. On separate banks compare the real quadrature. The smallest predicted change of its mean from 0 to 1 exceeds .03372, so absolute errors below .008 per mean separate the prediction from a frozen line at threshold .017. This is a required sensitivity. Number alone misses a frozen signal.

| Preparation | Flag per attempt | Exactly one given flag |
|---|---:|---:|
| Plain return | .003043–.003765 | .69054–.79509 |
| Corrected return | .002183–.002908 | .94365–.98693 |
| Early location mark, either turn | .25 | .00862–.02415 |

Opening alone, even resolving each of the 82 sharp patterns, gives at most .063251. No kinetic mass, change of owner or pure one-quantum preparation follows. OW04 keeps its radiative result.


## Recovering the oscillator

Use the [checked compact pair](../confined_birth/README.md) with signed seam incidence C, face areas A, face vector u, d = Cu, N = uᵀAu, shared seam j and p = dⱼ²/(7N). The faces have corner counts m,n and u = (n,−m)/gcd(m,n), zero elsewhere. Direct summation including all exterior neighbours gives Cᵀd = 7Au and Cᵀunitⱼ = Au dⱼ/N. Thus only d and a stationary component contribute at j, even in a larger degenerate frequency space. The [three-reading instrument](../confined_birth/single/README.md) extracted the stationary contribution.

Write e = dⱼ dᵀE/(7N), v₀ = dⱼ uᵀΦ/(3N), G = Eⱼ − e. The declared field bracket gives [e,v₀] = iK with K = 7κp/3 = 42p, and G commutes with both. Divide e,v₀,G by √K to get x,v,g. The step is v′ = v − 7x/9, x′ = x + v′. With ν = √(7 · 29/36) the oscillator coordinate

    B = [7(x − v/2) + 3iνv] / √(42ν)

has unit commutator with its adjoint and rotates by R = 11/18 − iν/3. A write J at j adds the real amplitude a = dⱼJ / √(36 · 7Nν). Read number or Re B after restoring the decoded axes.

Supply a canonical pointer Q,P. Each impulse with generator (x+g)(sQ+tP) changes v by −sQ−tP, Q by t(x+g), P by −s(x+g), all from the incoming readings. Use one free step between pulses. The rational axes in `compact.pulses` give a symplectic transfer with zero incoming-field block in the outgoing line. The two outgoing pointer rows kill g,Q,P and have determinant one on x,v. Apply `compact.inverse` locally. The original line is now available to read on the pointer.

Arbitrary local linear canonical pointer steps can be absorbed into the axes and final decoding. Use the first nonzero axis as (1,0). A shear fixes it and makes an independent second axis (0,t). A dependent axis has form (s,0), including zero. For four consecutive pulses with the last two unrestricted, the six required zeros on g,Q,P generate the unit ideal over the rationals in **both** cases. [Exact Gröbner reduction](capture.py) certifies inconsistency. Zero padding covers shorter consecutive windows. Other delays, extra oscillators, nonlinear detection and interventions on the field have no such lower bound here.

## From the return to the counts

Let b be the sum of the other sharp amplitudes on this line. The inverse removes the additional stationary translation. The orthogonal output is common since j has no other oscillating component. After this one step the [full relative phase](../confined_birth/README.md) including overlap is −1/12. The terms in a²+2ab cancel since Im R = −ν/3. An unknown background or private location record changes the calculation. Put θ = −1/12 or 0 after correction. Then

    u₀ = Rb,  v₁ = u₀ + (R−1)a,  φ = θ − Im(conj(u₀) v₁)
    z = exp(−|v₁−u₀|²/2 + iθ),  Z = 2(1−Re z).

The original-address return has amplitude (|u₀⟩ − exp(iφ)|v₁⟩)/√8 in coherent notation, hence probability Z/8. Square the first excited coefficient of the difference and divide by Z for the conditional one-count probability. The conditional mean B is (u₀+v₁−z v₁−conj(z)u₀)/Z. Free counts rotate it by R each time and preserve the number distribution exactly. Marking the address removes cross terms and gives the equal mixture at a quarter success rate.

`result.json` stores probabilities and quadrature means in units of 10⁻¹⁰, followed by separate count banks at the five waits. Each row gives flags, ones among flags, marked flags and marked ones among those. These are aggregate binomial draws with 2²² attempts per arm and seed 2026121704. The conditional Hoeffding radius √(log(2 · 820/.01)/(2 · flags)) gives simultaneous 99% bounds above .9181 for corrected releases and below .02688 for marked controls. Sampling checks the proposed sensitivity. It supplies no independent evidence for the assumed detector.

Run from the repository root with the project environment. Append `--mounted` for archive checks.

    python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.local_current.measure
    python -B -m pytest -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_04/local_current
