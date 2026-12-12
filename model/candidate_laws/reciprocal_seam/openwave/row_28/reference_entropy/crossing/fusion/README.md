# How much colour can other stocks cancel?

**The mean log dimension of the total colour sector on the receiving
side exceeds 0.50863 nats per booked transfer under the detector and
representation assumptions below.** This allows arbitrary correlations
with other stocks, including a conjugate triplet that could cancel the
incoming colour exactly. The measured correlation with the partner
left behind limits cancellation.

[Receipt](record.json) · [Frame and counts](read.py) · [Finite scalar proof](Fusion.lean) · [Controls](test_fusion.py) · [Transfer](../README.md)

## What the observers compare

A is the incoming stock after the first exchange. Its held partner R
stays outside with the source. The receiver turns the stock and
corrects the chart. After return the source compares A and R.
For example the [receiver panel](../panel.json) includes 1597151065
sending to 1597151067. Use the corrected plus counts with their trial
totals on charts 30 and 31. The bound needs no sharp charge reading.

Test an inside SU(3) action on A tensored with **any** finite unitary
representation B held on the receiving side. A carries one fundamental
triplet and two trivial levels. R is outside this action. B may be
correlated with both parties. On each total irreducible sector V let Z
act as log dim V. Multiplicity counts in the probability of V, without
enlarging its dimension. The expectation of Z enters the [finite
entropy formula](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L25-L65)
if these are the central sectors with maximally mixed edge factors.

Trust the [calibrated signed comparison](../../README.md) on A and R,
including the net electric shift q(final)−q(initial). The replacement
stock's charge cancels in the second exchange. All three colour levels
give the same outgoing shift for a given replacement. This argument
requires that other registers leave the calibrated effect unchanged.
The terminal simulator draws from a specified table. Its counts test
what this instrument can distinguish.

## From one signed comparison to a representation bound

Let D be the difference between corrected plus probabilities at the
two pulse signs, combined with the [blade weights and twelve-port
average](../README.md#a-joint-contrast-confined-to-one-sector). Normalize
the effect K so that its expectation is 15D/2. It vanishes unless A
and R are both in their colour blocks. Write P for the projector onto
vec(I₃)/√3 on those blocks, S for the symmetric projector and T for the
antisymmetric projector in the calibrated basis. Then

    K = P − (S−P)/20 − T/4.

Indeed the mean of |vec(Pⱼ)⟩⟨vec(Pⱼ)| for the twelve corrected
rank-one projectors Pⱼ is P/3 + (S−P)/30 + T/6. The reader verifies
every entry in the cyclotomic field of the actual pulses. Multiply
the difference between P and this mean by 3/2. The eigenspaces have
ranks 1, 5, 3. Each partial trace over A is the identity on the colour
part of R times the corresponding rank over three, by tracing the
identity, swap and P.

Write a = log 3, b = log 8 and l = 1.283. The operator inequality is

    Z ≥ a I − l(I−K).

Decompose B into irreducibles. Both sides preserve the blocks. When
A carries no colour, K is zero and l > a. On the triplet of A a
singlet in A ⊗ B requires B to be the conjugate triplet by duality
and Schur's lemma. Otherwise every dimension is at least three and
K ≤ I suffices.

On the conjugate triplet let Q project AB onto its singlet.
The remainder is the eight-dimensional traceless block. Thus
Z = b(I−Q). Define H = (b−a)I + l(I−K) on AR extended by identity
on B. We need H ≥ bQ. Since H is positive definite, this is equivalent
to b QH⁻¹Q ≤ Q by applying the norm test to √b QH⁻¹ᐟ². Compression
to the AB singlet takes the partial trace over A divided by three.
With d = b−a the compressed test on the colour part of R is

    b [1/d + 5/(d+21l/20) + 3/(d+5l/4)] / 9 ≤ 1.

Its value is below 0.999995. On the other two levels it is
b/(d+l) < 1. This covers all representations.

[Lean](Fusion.lean) checks the scalar implication given these
contractions. For a vector x and q = Qx, each residual is h times
the squared length of the projection of x − (b/h)q onto a K
eigenspace with H eigenvalue h. Add the four inequalities and use
⟨q,x⟩ = ‖q‖². The formal calculation uses rational lower bounds
for both log dimensions. The operator identification and detector
statistics are separate.

**Sharpness.** Equality in the compressed test occurs at l between
1.2829845117 and 1.2829845118. There H⁻¹ applied to an AB singlet
times a colour vector of R gives a null vector of H−bQ. Its K
expectation is about 0.36541. Mixing with an AR maximally entangled
pair and trivial B gives equality up to K = 1. This shows tightness
for this one statistic allowing arbitrary representations and joint
preparations. A singlet inside AB alone can reduce Z to zero and then
gives zero signed contrast. These are constructed controls.

## Measurement and uncertainty

Release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The receipt binds the signed archive and receiver panel by hash.
Split by chart and receiver status. Keep vacancies and doubles in
the reporting core separate, with the remaining bookings in a
third stratum per chart. Weight each stratum by its number of trials.

Within each stratum assume a common ensemble independent of setting
and separate Bernoulli draws for the calibrated comparisons. For
weights w on measured probabilities and sample sizes n use
V = Σ w²/n. Lower D by √(V log(300)/2) plus 10⁻¹² for probability
rounding. Hoeffding's inequality and a union bound cover the three
one-sided comparisons together at 99% under this sampling model.
The panels overlap. The calculation is retrospective and the
statistical allowance excludes systematic errors.

| Bookings | Trials | D | Lower ⟨K⟩ | Lower ⟨Z⟩ in nats |
|---|---:|---:|---:|---:|
| All signed original singles | 2,412,415 | 0.079559 | 0.540161 | 0.508639 |
| Known vacancy or double in core | 586,603 | 0.082984 | 0.507444 | 0.466663 |
| Complement | 1,825,812 | 0.078458 | 0.523512 | 0.487278 |

The [matched sharp panel](../README.md#entropy-from-that-overlap)
gives a separate improvement under its own joint 99% statement.
Retain the nonnegative cost on the non-colour blocks. Then
⟨Z⟩ ≥ (a−l)p + l⟨K⟩ for incoming colour probability p.
There p < 0.601846 and ⟨K⟩ > 0.499203 give more than 0.52950 nats
for the 586,603 bookings.

## Consequence for the area hypothesis

The [proposed pixel](../../../static_cap/README.md) gives
0.40774206035 nats per cell. One such prepared total sector per cell
at the measured distribution exceeds that budget. Even allowing other
nonnegative contributions, the incidence must be below 0.80164 per
cell if each counted sector contributes additively as an edge factor
on the same cut. Several observations of a common factor cannot be
added this way. Nor can the number of bookings over time substitute
for an incidence on a single cut. The [undriven test](../../undriven/README.md)
uses a different ensemble. The geometric identification remains open.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.crossing.fusion
d=model/candidate_laws/reciprocal_seam/openwave/row_28/reference_entropy/crossing/fusion
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Fusion.lean")
~~~
