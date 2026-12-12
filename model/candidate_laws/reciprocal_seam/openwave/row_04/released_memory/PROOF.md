# From the first visibility to a bound for every return

## Domain and observed events

The [three released births](../../row_23/released_onset/PROOF.md) use 80 owners, 105 enrolled seams and 27 merged faces. Keep both private coin outcomes. In each column absorb the minus sign into the second word. The two orthogonal words exchange the upper and lower single and differ by a shift of three electric units on that seam. The encoding includes that shift. A tag u in {1, −1, i, −i} prepares (|0⟩ + u|1⟩)/√2. The unchanged input is u=1. The sender is trusted to apply the phase before release and to leave no extra tag register available to the reader. The two other births have their ordinary phases. No branch or placement is selected for a good return.

The [quiet lemma](../WeakRelease.lean) and native service checks keep each single at home. The [free field](../../../SPEC.md#electric-seams) acts within each address sector, so both other pairs' final charge locations b are uniform, independently of the tag. Their order is increasing by first owner, excluding the target. The first bit varies fastest. All clock counts are matched continuing records under the declared calibration. The clock correspondence, field chart, transverse vacuum, electric phase convention, action unit and terminal inverse are the supplied [construction](../../../SPEC.md#declared-construction). Intervening bookings, missing records, thermal backgrounds and errors in the release itself are outside this bound.

On separate copies the observers record the complete inverse birth with a final relative factor a=1 or i. The two spectator charges can be read after this return. The inverse removes the target translation in the comparison. For a conditional history overlap z_b,

    P(blank | u,a,b) = (1 + Re(a u z_b))/2
    P(word 0 | u,a,b) = P(word 1 | u,a,b) = (1 − Re(a u z_b))/4.

Subtract both nonblank counts from the blanks in each setting. The first contrast minus i times the second has expectation u z_b within b. Averaging after multiplication by the conjugate of the input tag reconstructs z_b. Only the final comparison uses the input tag. No feedback to the detector is needed.

## A bound that allows correlated replacement messages

For an arbitrary device use the signed counts divided by the entire setting count, without conditioning on b. Write w(u,b) for the complex contrast in that convention. For a fixed unit phase f_b per word, the score is

    S = 1/2 + Re Σ(u,b) conjugate(u f_b) w(u,b) / 8.

For the chosen law w(u,b)=u z_b/4. For an ordinary replacement independent of u the sum vanishes. More generally suppose the channel from the encoded qubit to a trusted output qubit and classical message only measures then re-prepares. Incorporate the report into its outcome k. Write its measurement effects as p_k (I + m_k·σ) with Σp_k=1 and |m_k|≤1. Rotate each output Bloch vector by the specified message correction to get r_k with |r_k|≤1. Equatorial averaging gives

    S = 1/2 + Σ p_k (m_kx r_kx + m_ky r_ky)/4 ≤ 3/4.

Measuring along X and resending the result attains equality. The bound requires random independent inputs, no label side channel, common channels across settings, no discarded events and calibrated qubit effects. The setting may not be exploited to prepare distinct output ensembles. The [linear check](check.py) uses independent [charge and optical records](../../row_23/released_onset/prediction.py) to predict f_b before scoring. All ten banks on each contact exceed 0.9723. Even if b is biased, each joint signed statistic averages independent variables in [−1,1]. With 2³³ simulated draws per setting the probability of an error over 0.0001 in any of 3,840 real components is at most 7,680 exp(−2³³ × 10⁻⁸ / 2) < 2×10⁻¹⁵. The score error is at most 2√2 × 0.0001. These are sampling statements for the simulator.

## Exactly which decoder needs the reports?

For messages that group spectator words into cells B, a single best phase within a cell aligns its vector sum. Thus

    S_best = 1/2 + Σ_B |Σ_(b in B) z_b| / 8.

There are 1, 7, 6 and 1 partitions into one through four nonempty cells. Random assignments of b to messages mix deterministic encoders and cannot raise the optimum by convexity. The code searches all partitions independently at each wait and target. The best four-message score is (1+|z_b|)/2 when the conditional magnitudes agree. This is a reconstructible overlap. It presumes either knowledge of the frame or its calibration using separate copies at that wait. A single fixed frame for all waits is a different experiment.

## A chart certificate with one positive calibration wait

Use the [free Weyl calculation](../../row_23/delayed_contact/PROOF.md) and [three-birth reduction](../../row_23/released_onset/PROOF.md). Write C for signed face incidence, A for the diagonal with corner counts divided by six, H=CᵀC and a=A1. Exact rational LDL decompositions of

    H − A + 2 aaᵀ / Σa       and       9 A − H

have strictly positive pivots. Since C1=0 the constant face is the only zero mode. On its A-orthogonal complement the 26 squared singular values λ of C A^(−1/2) satisfy 1<λ<9. For seam s write p_j for the squared projection of the seam basis vector on left mode j. The sum of projections and their first weighted moment are exact rational numbers fixed by the release geometry,

    r = Σ p_j = C_s (H + 11ᵀ)⁻¹ C_sᵀ,     m = Σ λ_j p_j = C_s A⁻¹ C_sᵀ.

The first identity projects on the column space of C. The added constant direction is killed by C. For cos φ_j = 1−λ_j/18 the visibility at record n is independent of the spectator word,

    |z_b(n)| = exp(−L_n),    L_n = Σ g_j (1−cos(nφ_j)),
    g_j = θ p_j / sin φ_j,  θ = h q²/(2κ) > 0.

The registered h=1/3, q=3 and κ=18 give θ=1/12. Only positivity and common scaling are needed here. Mutual phases rotate the overlap without changing its length. This uses linear field evolution with the same vacuum covariance for all three translations. On [1,9] the [checked inequalities](Memory.lean) give

    1/sin φ ≤ 7/2 − λ/4,      tan(φ/2) ≥ 7/60 + λ/20.
    G = Σ g_j ≤ R L_1,         R = (7r/2 − m/4)/(7r/60 + m/20).

Indeed the numerator bounds G/θ above and the denominator bounds L_1/θ below. At every finite wait L_n ≤ 2G. If the first visibility is at least v>0, then L_1 ≤ (1−v)/v and the four-message score is at least **1 − R(1−v)/v**. This uses exp(x)≥1+x twice. The Lean file checks the scalar and sum inequalities. It assumes the optical reduction and measured premises. The [reader](measure.py) checks the exact pivots, moments and rational floors.

For the conditional estimates use the actual spectator counts, at least 2³⁰ per class. Conditional on those counts, the union bound for a blank frequency error exceeding 0.0001 is at most 7,680 exp(−2 × 2³⁰ × 10⁻⁸) < 0.000003623. Thus each reconstructed complex visibility has error below 0.0003 and every partition score has error below 0.00015. At the first return round each length down to eight decimals, take the least and deduct 0.0003 plus an **assumed** 0.0001 additional visibility uncertainty. The latter allowance does not cover a wrong chart, missed phase channel or unstable clock. No extrapolation of count accuracy to unmeasured waits is needed.

Spectral endpoints alone allow too much weight at the least visible frequency. Even on the fourth wait, using only d=min(1−cos(4φ)) on the allowed band gives (1+|z(4)|^(2/d))/2 near 0.960, 0.939 and 0.938. The first three endpoint tests are weaker. The two measured chart moments remove this ambiguity with one positive wait. Zero positive waits cannot suffice in the stated unknown-gain family. Quadrupling θ keeps every initial return and fails the comparison later. This minimality concerns the visibility calibration alone.
