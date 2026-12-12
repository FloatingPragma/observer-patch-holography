# From source readings to a crossed payment

## Source, probe and clock

Use the strict service, [dressed swaps](../../../electric.py), [c1–c4 and c6](../../../SPEC.md#declared-construction) and the [same phase convention](../free_scale/README.md) as in the earlier bridge control. The strict service identification and gateway observations are in [records.json](records.json). In `route` each row is two triples of owner, gateway slot and material port followed by rank. The service rank identifies an opening. The clock counts the two holders' matched continuing records under c3. The [chart loader](acquire.py) checks both the Level 4 mounted manifest and chart digest. It enumerates strict bridges by checking reciprocal primary service pointers on enrolled bridges.

Place the double on 3665, vacancy on 3676 and colours on 3670, 3664, 3666. The probe's vacant seat is 3667. Use neutral single stocks elsewhere. The sharp initial fields on the five tree edges have outward divergence equal to these charges. For each side assignment and private coin, the actual dressed transposition 3670↔3667 is the three forward exchanges followed by the reverse exchanges excluding the last. It restores all intermediate stocks. The same operation returns the probe. The acquisition checks every intermediate Gauss relation. Swaps and apparatus gates are staged between field appointments.

Call the vacancy and double blank B. Let L have the negative charge at 3676 and R at 3665. On B and R, n = 0, on L, n = 1. For a sharp readout on 3665→3676 the initial bridge field is E = −1 + 3n. The field during a visit is E+1. The bridge is in no cycle. Its c2 update has zero face coefficient. Exterior paths can radiate during a visit, but any exterior shift in a given schedule is identical on all source alternatives. A net endpoint transposition restores every intermediate stock. On each path edge the net shift is determined by the total change of charge to one side along the path, independent of intermediate stocks. The common exterior thus factors out, even for an arbitrary common initial exterior wave. This concerns the bridge meter only. It gives no work bound for the rest of the apparatus.

On an independent charge copy the actual price of the next probe crossing is

~~~text
W = ⟨( (E+1)² − E² )/18⟩ = −1/18 + P(L)/3.
~~~

The final location reading can equivalently be obtained from the two different signed changes of squared flux. B and R share their price and remain separate outcomes. The cross-work between sharp addresses is 1/3 for any central offset. That is an exact consequence of the electric square ([Lean](Price.lean)). The registered phase uses c4 including bridges. Electrical costs in units of 1/18 are kept distinct from action calibration.

Let ω be the phase of L relative to R per empty record, writing the amplitude as exp(−iω). For one extra record across the bridge write the additional angle δ. Each calibration is made with the strict column and its adjoint. For no turn and a quarter turn of −i on L the blank probabilities give cos θ = 2P₀−1 and sin θ = 1−2P₁. Use θ at waits 0 and 1 and the principal small-angle convention. The ledger independently gives ω = 3/(6κ), δ = 6/(6κ) from the differences of squared fields. B and R have identical phases. Pulse placement within one window cannot change these phases if the exposure is fixed.

The result does not assume an independent physical length. Let d count the single enrolled bridge on which switching L and R changes the sharp flux. The measured endpoints are equally likely. Thus R, the rms radius about their mean, is d/2. In the expressions below the location label R occurs only inside the basis definition and functions of positions. On this one bond the differential spatial phase is q = 2uδ/d. Both the product qR and the price prediction are insensitive to a common rescaling of d.

## The switching histories

Absorb the sign of the strict term for charge on 3665 into its basis vector. Both private coins have identical columns. In this convention the strict column is (L+R)/√2. Each c1 echo J swaps the column and B while fixing (L−R)/√2. This specifies a coherent apparatus action on the orthogonal direction. It uses the same choice as the [two-cut test](../two_cut/README.md). Free field steps alone cannot supply J. No fresh primary service is booked on the blank or any other contact during the waits. An ordinary strict service of a reconstituted double and vacancy would be an additional operation. Only the prescribed c1 contacts, visitor exchanges and continuing field records are included.

In separate copies record n before each echo. This is a **charge-only** record. Do not distinguish B and R at the intermediate observation. All outcomes, including the final B, count. In the first bank `history` gives the two bits and the three final probabilities B, L, R in units of 10⁻¹². Divide by 10¹² once across all histories. The probabilities of the initial and intermediate pairs 00, 01, 10, 11 are 3/8, 1/8, 3/8, 1/8 respectively. Their joint frequencies with a final L are 1/32, 1/32, 9/32, 1/32. Half the charge histories switch. These records determine the magnitudes of the four path amplitudes on unmarked copies. J determines their signs.

Let z and w be exp(−iθ₁), exp(−iθ₂) with the two respective dwell angles, including any masks. The amplitude depends on the first bit via z and the second via w. Acting twice with J on the opened column gives

~~~text
A_L = (1 − w + 3z + zw)/(4√2).
P(L) = 3/8 + (cos θ₁ + cos θ₂)/8
             + (cos(θ₁+θ₂) − 3 cos(θ₁−θ₂))/16.
~~~

Both private coins are included in P. The constant and pairwise harmonic coefficients also follow directly by multiplying the measured square roots with their signs. Marking the intermediate bit removes cross terms between different second bits, giving 3/8 + cos θ₁/8. Marking the initial bit instead leaves 3/8 + cos θ₂/8. The unperturbed opening and the subsequent marked and unmarked histories are different preparations. No measurement of a sharp trajectory is assigned to a coherent trial.

## Two price tests

For window length T, common mask m and offsets x,y the angles are

~~~text
α = T(ω + δ/2)
θ₁ = α + (u+x)δ + m
θ₂ = α + (−u+y)δ + m.
~~~

On each of the two masks 0 and π/2, form the measured mixed work

~~~text
G_m = (W(+1,−1)+W(−1,+1)−W(+1,+1)−W(−1,−1))/(4 sin²δ)
    = cos(2uδ)/16 + cos(2α+2m)/48.
~~~

Each offset combination keeps its total exposure as u varies. Single-window terms vanish by subtraction. The denominator is exact by the [finite trigonometric identity](Price.lean), with no weak-drive extrapolation. The mean G cancels the second term. In the single-echo control the intermediate mask and return are both absent. Only the sum of angles plus the last mask enters. It gives a constant G across u. The two marked versions give zero mixed response. Neither free propagation nor static charge placement alone produces the change.

The second bank uses x = y = 0 and **no differences of dwell times to compute the payment**. Uniform common m = 0, π/2, π, 3π/2 gives zero mean phase factor for histories differing in total n. Only 10 and 01 interfere. Their frequencies conditional on the measurement protocol above predict the absolute contribution to the next price as

~~~text
2 × (1/3) × √(9/32 × 1/32) = 1/16.
~~~

With the strict signs the contribution is −cos(2uδ)/16. With a permanent intermediate charge mark it vanishes. With a half turn added only on the second echo its sign reverses. The mean price of the marked copies, −1/18 + (3/8)/3 = 5/72, is independently predicted. The two bank predictions therefore agree. An arbitrary static profile power is nonnegative. For this particular radius the exact identity 16G = 2 cos²(qR) − 1 also shows why a signed affine transformation of power fits. The independent mark and measured prices establish which operation supplies this reading. They do not establish a different microscopic electric law.

## Numerical checks and limits

Each count is a deterministic probability rounded to a grid of 10⁻¹². No shot uncertainty is claimed. A grid unit per bin changes a work mean by less than 4 × 10⁻¹³. The two-angle calibration then has error under 4 × 10⁻¹² radian per phase and 8 × 10⁻¹² in δ. For the smallest δ = 1/27 the denominator sin²δ exceeds 0.0013. The four-visit mixed difference thus has rounding error under 4 × 10⁻¹⁰, and its calibration adds less than 10⁻¹⁰ at the observed magnitudes. The phase error over 2 × 128 records is below 4 × 10⁻⁹. The [reader](read.py) allows 10⁻⁸ for the mixed terms and 10⁻⁹ for the direct averages. The first half crossing brackets are separated well beyond these errors. The [tests](test_price.py) check all three individual outcomes of every direct setting, including the two that agree on price.

A phase gradient between opposite switches is a resolution calibration for a particular two-contact instrument. It is not independently varied wavelength at fixed contact dynamics. The bridge, its two addresses and their charged motion under c1 are observable here. One needs an independent scale on a released charged source before inferring the full physical running of the interaction.
