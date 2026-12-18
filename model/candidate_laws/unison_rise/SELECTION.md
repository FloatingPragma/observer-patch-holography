# Can a local preparation select the rolling branch?

## Protocol fixed before the follow-ups, 18 December 2026

**2a · Matched preparations.** Use the same Level 3 allocation 25501 and optical service as [Rise](PLAN.md). Compare an optical slip plus kick A with a one-parameter weighted dilation B. For f(q) = (3q⁵−q)/4 and ε = 1/32 the programmed openings are

    A = (q + εp, p + ε[f(q)−q/2]),
    B(β) = ((1+β/2)q, (1+3β/2)p).

These are finite changes at preparation. Use q = 5/4 and velocities −3/4 (Rise), −5√369/128 (a known null control), and −49/64 (a positive control). Fixed inputs label and validate the tests. The matcher sees measured mass intervals alone. Each preparation runs through the full settlement with fresh laboratory counts, matching the shared allocation and Arc field. Check delivery to homes 0 and 15. Archive compact measurements and receipts, with deterministic replay from the recorded inputs.

Match β between −1/16 and −1/64 by interpolation or bisection using only the [near-source mass estimates](PROBE.md) in bins 1–3. Use the average positive mass, taking square roots after enclosing the mass squares. Retain a bracket resolved against the stated rounding bounds. Reserve the mean mass at 35–37, the final three active bins of this allocation. Compare A minus matched B, propagating both the measurement and bracket uncertainty. Expect positive, zero and negative for the three tests respectively. A bracket crossing zero is unresolved. Retain unavailable windows or failed bracketing. No extra trajectory may use the held window to tune β. This comparison uses a deterministic wave instrument. The separate spin counts have sampling noise.

## Result

[Reader and sampler](selection.py) · [All 21 trials](selection.json) · [Replay and controls](test_selection.py)

Homes 0 and 15 confirmed the same active digest on each settlement. Both saw 37 active writes, then sealed at counts 85 and 82 respectively. All three tests had complete windows. The measured contrasts resolve both signs of departure from zero, including the small negative energy of the main Rise preparation.

| Opening | E from preparation | β bracket from bins 1–3 | Held mean mass A minus B, bins 35–37 |
|---|---:|---:|---:|
| Rise | −9/16384 | [−.037520, −.037468] | [+.002026, +.003455] |
| Null | 0 | [−.037544, −.037492] | [−.000711, +.000696] |
| Positive | 379/16384 | [−.038603, −.038550] | [−.059662, −.058930] |

The intervals round outward. The null is compatible with nearby nonzero energies. It is a control with an intentionally chosen release. The positive preparation here differs from the −25/32 control of the [main runs](candidate.py). The label E is shown for validation and never enters the matcher.

Each case used one A and six B settlements, including both outside controls. Every run replayed the same shared Arc field. The sampler temporarily adds one preparation to the local opening table, audits the resulting versions and checks both inboxes. The search sees only the first mass interval from each trial. Linear interpolation of the bracketed residual gives a candidate β, rounded to a multiple of 2⁻³⁰. Once its uncertainty includes zero, two nearby trials enclose the root by strict opposite signs. Each initial offset is 1.5 times the total residual interval width divided by the estimated slope. The held reader runs after the bracket is fixed.

The JSON records the streams, active and local digests, both mass intervals and pooled spin successes in order free X, free Y, biased X, biased Z. Each entry pools 3 × 1280 × 256 binary trials per axis. These counts document a separate instrument and play no part in the mass bounds. No full extra tapes are required to replay the follow-ups. Run `python -B -m model.candidate_laws.unison_rise.selection` from the repository root. The replay test regenerates and compares the saved summaries.

## Why the matching test selects zero

For a positive homogeneous solution q of the [rolling equation](ROLL.md), p = q′ and E = p² + (q²−q⁶)/4. The two preparation directions satisfy

    det [ (p, f(q)−q/2), (q/2, 3p/2) ] = 3E/2.

Consequently A = B(β) for some β exactly when E = 0, with β = 2εp/q. This works at arbitrary positive q. The test never needs to measure the internal initial pair directly. Two changes with one compensation strength and one more reading than fitted strengths suffice in this class.

There is a symmetry motivation. On the unit round optical cylinder let n be a degree-one spherical harmonic and h″+h=0. The vector field h n ∂η − h′∇n has infinitesimal conformal factor h′n, by ∇²n = −n times the sphere metric. Its action on a homogeneous primary of weight 1/2 has coefficient y = h p + h′q/2. At the release epoch the two initial pairs (y,y′) from cosine and sine are precisely the two preparation directions. Existence of a nontrivial generator leaving the profile fixed requires (h q²)′ = 0, equivalently r = q⁻² proportional to h. The identity r″+r = 6E r² then forces E = 0, and conversely. An ordinary change of units cannot do this. The finite A and B ports use these tangent directions as **linear changes of preparation**. They are extra services. They do not implement a finite spacetime symmetry or follow from existing reversible spin controls.

To check the result by measurements, write z = q_A−q_B and w = q_A+q_B. Then z″ = c(t) z with c ≥ −1/4 by the divided difference of f. Two different solutions cannot cross twice in optical span less than 2π. Otherwise integration between the crossings gives ∫z′² ≤ ∫z²/4, contradicting the Dirichlet bound ∫z′² ≥ (π/span)² ∫z². Equal means of q² on two disjoint windows imply a zero of z in each since w > 0. Thus the readings determine whether the two preparations coincide.

The sign can be checked without differentiation of noisy readings. Let C,S solve the difference equation with respective initial pairs (1,0),(0,1). Then

    z = z(0)[C+(3p/q)S] − (3εE/q) S.

For each of the two ordered windows let Kᵢ,Lᵢ be the means of w[C+(3p/q)S] and wS. Their determinant K₁L₂−K₂L₁ is positive. Indeed for t < u the factor C(t)S(u)−S(t)C(u) starts at zero with unit derivative at t and cannot vanish again in this span. Also K₁ > 0 because the first three bins have width below 0.185 and C+(3p/q)S is bounded below there by cos(t/2)+(6p/q)sin(t/2)>0. This comparison follows by solving with the positive sine kernel for the extra term (c+1/4)z up to the first possible zero. At a first-window match, the second contrast is therefore

    −(3εE/q)(K₁L₂−K₂L₁)/K₁.

## What the interval covers

Each three-bin mean encloses the [mass-square reading](PROBE.md#decoding-and-held-tests) by taking square roots of its positive bounds, averaging, and allowing 10⁻⁹/δ for integration error plus 10⁻¹² for arithmetic. The massless channel must contain zero. The [Taylor enclosure](NUMERIC.md) is checked on each opening. The test additionally widens each opening component by 2⁻⁴⁹ to cover representing the irrational null and evaluating the preparation. These uncertainties refer to the calibrated noiseless stencil and integrated equation only.

For B across the search interval, its energy decreases with β since its derivative is 3(1+3β/2)p²−q f((1+β/2)q) < 0 here. Its maximum is below .060. Since (.9²−.9⁶)/4 exceeds .060 and B starts above 1, it stays above .9. The sensitivity to β solves the linearized equation with initial pair (q/2,3p/2), positive on the first window by the same comparison as K₁. Hence the exact matching β exists uniquely inside the measured bracket.

The held mass as a function of β is convex. The second variation has zero opening and forcing f″(q_B)(∂β q_B)² ≥ 0 with the same positive response kernel. Thus q_B and q_B² are convex. This argument first applies while all paths exist. The upper bound by the two outside paths then prevents earlier blowup of any intermediate path. To bound the held mass everywhere inside the bracket, take the larger endpoint upper bound. For the lower bound extend the two outer secants inward, allowing both endpoint errors. Take the larger of their separate minima across the bracket. Subtract this full enclosure from A's held interval. This accounts for all possible first-window matches without choosing the best held fit.

## Does any existing law require this preparation?

No such implication follows from the [gauge conditions](GAUGE.md). The same reversible control class accommodates every opening above. The [A3 premise](../../../docs/BASIS.md#the-three-premises) minimizes relative entropy against a declared reference with stated constraints. For a finite counterexample choose equal prior weights on the three programmed openings with a preparation label and the same conditional apparatus. Apply the [opening-load constraint](../unison/PREMISES.md#a3-and-the-choice-of-reference) against uniform loads. Its likelihood tilt depends only on the loads, leaving the three labels equiprobable. Even a zero *mean* energy can be obtained by mixing Rise and the positive control with weights 379/388 and 9/388 respectively, excluding the zero branch entirely.

Conditioning a prior on passing a measured contrast selects a posterior on preparations. A finite tolerance admits a band of energies. Requiring exact rank loss is an additional physical premise. Within this family it selects the positive-amplitude solution at E = 0 up to an optical shift, subject to service limits. The unbounded focusing potential and the growing perturbation in [the stability analysis](ROLL.md#branches-errors-and-stability) preclude interpreting that statement as a unique stable vacuum. An independent requirement that the two preparation responses be redundant remains open.
