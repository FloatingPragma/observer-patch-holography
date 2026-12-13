# Which price follows from turning up all four visits together?

**A continuous generator starting at zero assigns 3.473363 radians per sweep to the cheapest pair of isolated six-holder determinants.** A preparation with uniform neutral order attains that price. The [four-delay comparison](count_energy.md) assigns a different minimum, 2.970769. The instruments still agree on every full sweep. Six of the 120 individual lines on each side change by one turn.

[Calculation](fragment_flow.py) · [Receipt](fragment_flow.json) · [Integer certificate](test_fragment_flow.py) · [Price during motion](../row_13/late_cost.md)

## Prepare a pair and compare the middle write

Use the [twelve holders](../row_13/fragment_meter.md) from 1557806156 to 1557806862 with zero exterior, all writes retained and the fourth visit present. The wiring and priorities come from release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Each half carries three positive ranks with alternating colour tensor, one lower and two neutral ranks. The isolated comparison replaces the exchange across the middle with its electric wait. One sweep is four continuing records on each holder.

Supply the lowest line from the first table row on both halves. Numbering the [registered sweep readings](count_energy.json) from zero in increasing phase, this is line 30 on each side, replacing 28. Prepare all six orders of two uppers and two vacancies with equal amplitudes. At count four the middle holders ask whether their shared electric write is nonzero. It stays zero on the isolated pair. With the actual bridge restored it is nonzero with probability **.33160615**. The same preparation serves both comparisons. A single cut reading distinguishes these operations. It does not measure the number of whole turns.

For the embedding, erase the distinction between upper and vacancy in each half's word. Each remaining amplitude on the even neutral line is √2 times either original entry. Multiply the two reduced amplitudes, then attach the uniform combination of the six neutral orders and the two colour tensors. All equal-neutral exchanges preserve this uniform combination. Other exchanges merely reassign the neutral ranks. Thus the isolated evolution carries the same two reduced lines even on the components with both uppers on one side. This gives the [global K = 1 sector](companion_shift.md). The test checks return with the predicted phase in the 69,300-dimensional compressed guide. The additive interpretation uses the same isolated calibration on these equivalent neutral copies.

## The extra premise

At parameter d replace each isolated visit exp(−iHⱼ) by exp(−idHⱼ). For the ordered product U(d) require a continuous Hermitian K(d) with K(0) = 0 and exp(−iK(d)) = U(d). This defines the generator of a complete sweep. It is a mathematical interpolation. The registered clocks supply only the unit setting. A price per visit averaged along the motion has another definition.

The left visits use links (4,0), (3,1), (2) and a wait, numbered from zero. On the right the first three visits reverse order. With symmetric visit matrices and final wait D, the right sweep is D U(d)ᵀ D†. Its eigenvectors are the left conjugates acted on by D, with the same eigenvalues. Reflection reverses the six positions in the reduced word basis. The other symmetry interchanges upper with vacancy. Both commute with each visit. Their joint signed orbit sums give four blocks of size 30. In a block the sum of the four generator traces is

    T = 420/27 + m π/4.

The first term counts the same 420 units of squared cuts at every visit. The code restricts each integer exchange operator I − S, retaining the sign for adjacent positives, and sums its traces to get m. Determinants imply tr K(d) = d T within a preserved block by continuity from zero.

| Reflection | Neutral exchange | m | Turns at d = 1 | Minimum | Maximum | Lines raised / lowered relative to four delays |
|:--:|:--:|---:|---:|---:|---:|:--|
| + | + | 168 | 7 | 1.736682 | 7.768570 | 28 / 30 |
| + | − | 192 | 11 | 2.357487 | 8.484654 | none |
| − | + | 172 | 7 | 1.881652 | 8.080426 | 33 / 35 |
| − | − | 188 | 10 | 2.130111 | 8.087344 | 31 / 36 |

Within a block, raise the indicated number of smallest phases in [0,2π) by 2π. This attains the required trace with width below 2π. The next section checks that this choice actually continues from zero. Endpoint errors in the computed phases are below 2 × 10⁻⁷ before display rounding. The four-delay winners exceed the runner-up by over .116 in probability, so the differences persist at the stated 10⁻⁶ frequency tolerance.

Compare **the very same pair of line 30 preparations**. The four-delay meter selects one additional turn per side, giving 16.039734 radians in total. The sum of the two measured visit costs is 15.523020. The ramp gives 3.473363. A threshold based on one of these comparisons cannot be used with a packet weighed by another. In particular the [visit-cost crossover](../row_13/late_cost.md) compares visit costs on both sides.

**Even if one requires only the same block trace**, no other log can have a higher minimum in that block. Raising the lowest line requires a whole turn and forces a turn off another line. The original width was below 2π, so that other line falls below the old minimum. Thus under these traces some additive pair in the neutral symmetric sector costs less than 3.474, independently of which lines get the turns. This bounds the threshold from above. It does not prove an energy below threshold on the joined guide or price every possible division.

## Following an empty arc instead of labelling every crossing

At each tested d, choose the phase representatives q by the trace rule above. Put a cut halfway around the unused arc of size g = 2π − (max q − min q). The integer checks below enclose the centre sweep by a unitary W with exactly these phases within operator error 10⁻⁷.

For each dyadic interval of length h, its centre passes g > 16h + 1.9 × 10⁻⁶. The distance in the complex plane from the spectrum of W to the cut point is at least 2 sin(g/4) ≥ g/π. Meanwhile the sweep moves by at most 5h from its centre because the sum of generator norms is at most 5π/2 + 4 × 32/108 < 10. Therefore the cut stays empty on the whole interval. The test covers [0,1] with 96, 15, 64 and 70 intervals respectively, including both ends of each interval.

At the centre join W to the actual sweep by the short unitary rotation, which stays within 10⁻⁷ of W. Its phases move by at most 2 × 10⁻⁷. The sum of the proposed phases agrees with d T to within 2 × 10⁻⁸. The true sum on this cut therefore differs from d T by less than one turn and must equal it exactly by the determinant. The trace equality extends throughout the interval. At a common endpoint, moving from one cut to the next can only change representatives in one direction, so equal traces imply identical assignments. The branches agree even on degenerate eigenspaces. At zero the trace fixes the scalar log to zero.

At d = 1 the 120 phase centres are separated by over 1/1500 radian, including the wrap. The discriminant of the sweep is analytic and nonzero there. Degeneracies on the ramp are therefore isolated. Any continuous generator commutes with the sweep, hence respects its reflection and neutral symmetries at simple points and everywhere by continuity. In each block a competing branch equal to ours at one point must agree nearby because our spectral interval fits strictly within one turn. Equality is both open and closed along the ramp. This proves uniqueness under the extra premise.

## How the integer check bounds rounding

The eigensolver only proposes a basis V and phases q. The verifier rounds them to multiples of 1/Q with Q = 2⁴⁶. It uses two base-2²³ limbs for each real matrix multiplication, evaluating floor(XY/Q) exactly on scaled integers. The input magnitudes are bounded by 64Q. A sum of 30 high-limb products fits signed 64 bits, as do the smaller low and mixed terms. Products of complex matrices cost at most 90/Q in operator error by the entrywise bound.

A visit argument A has norm below 4. Its grid approximation differs by at most 6/Q per entry including π, division and duration rounding. The diagonal comparison angles are reduced by a whole turn where needed. The test evaluates each exponential by 32 Taylor steps in descending order, starting with the identity. The exact partial tails have norm at most exp(4) < 55. With computed tails bounded by 60 the error introduced at a step is at most (180 × 60 + 90)/Q, including multiplication and division. The accumulated error through any tail is at most exp(4) times this amount, justifying 60 by induction. The final remainder is bounded by 4³³/33! by unitarity. Each exponential error is below 10⁻⁸.

Both V†V − I and the four-visit residual U V − V diag(exp(−iq)) are checked componentwise to 1000/Q in the grid calculation. The Gram error is below 10⁻⁹ in norm. Replacing V by its unitary polar factor costs less than 10⁻⁹. The five exponential errors, product roundings and this replacement together leave the claimed 10⁻⁷ bound.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.fragment_flow"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_fragment_flow"
~~~
