# Can the same moving record survive complete sweeps?

**Yes for any finite number of moves, with losses.** Start with the [recorded one-link move](whole_move.md) that keeps all three ordered charges and signs and rejects every contiguous colour-singlet division. On either mobile guide the chance of repeating those answers at **each** of the next four visits and moving back at the fourth is between **.016 and .118**. The bound includes the disturbance of the earlier records. It applies again after every success.

**Perfect retention fails even with no intervening measurement.** Start anywhere in the successful sector. Leave the whole guide alone for eight visits. Even accepting *all* orders of the three charges, the probability of passing again is below .692. No freely preserved subspace gives this complete reading with certainty on every sweep. One sweep alone would miss this failure.

[Receipt](whole_sweep.json) · [Calculation](whole_sweep.py) · [Integer and independent native checks](test_whole_sweep.py) · [Which divisions count](singlet_cuts.md)

## What the holders compare

Use the [N](mobile_nine.md) and [P](../row_14/mobile_charge.md) simulations on the same ten holders, 1557806147 to 1557806862 in receipt order, with companion 1557806145 parked to the left. Level 202 radius 7,904 release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts. Keep the exterior fluxes zero, the faces parked and the full registered visits including field writes. The companion stays outside the tested nine. Its link contributes only a common phase within each preparation. Use the same matched continuing records, including waits. One sweep is four consecutive visits in the cycle A (6,2), B (7,1,5), C (4,8,0), D (3) by left seat, numbered from zero.

At each specified stop sort the nine occupied seats into three consecutive triples. Require two positives per triple with an even exchange sign, and reject every split into contiguous singlets. On the [signed colour space](collective.md) this means that both end ranks must be positive. A weak end would be a singlet alone. With positive ends the only possible split needs two alternating triples of positives, incompatible with an even first pair. Record the place α of the minority triple charge on success. The other two charges are equal. The resulting projector Qα accepts every internal order and vacancy arrangement giving that answer. The coarser binary question Q accepts all three orders coherently. Neither test records individual colour names or which member changed partners.

The answers need the supplied occupancy, charge and joint colour detectors and coherent projections within each answer. A successful Qα leaves 2 × 3 × 2 choices of weak positions in the triples, ten vacancy positions, and **one** three-even colour direction per layout. Thus there are 120 directions per order and 360 for Q. The bounds below cover every input in these spaces, including mixtures and disturbed branches outside the two low lines. They allow indistinguishable rearrangements. They retain the definition by consecutive occupied triples.

## A repeated move on the same trial

After C, a successful 4 to 5 move leaves the vacancy at 4. A successful 5 to 4 move leaves it at 5. On that trial require Qα again after D, A, B and C. At the last stop also require the opposite centre. Only C exchanges across link 4, so the last contact must have moved the centre back. Withhold that exchange while keeping its electric wait and every reverse rate vanishes.

Let Y insert the 120 layouts for α. Let Xₕ select the twelve coordinates where the vacancy is at h. For a visit j with native unitary Uⱼ put Rⱼ = Y† Uⱼ Y. The joint success operator, with h the **previous** vacancy, is

    X₉₋ₕ† R_C R_B R_A R_D Xₕ.

Its squared singular values lie between .016 and .118 for either direction, all three orders and both guides. No intermediate branch is returned to a low line. Thus on the supplied two-line launches, counting every initial attempt in either chosen direction, the first move and k further reversals together have probability above **.0104 × .016ᵏ** on N and **.0063 × .016ᵏ** on P, using the original [one-move precision assumptions](whole_move.md#cross-checks). Conditional on that first success the probability is below .118ᵏ for positive k. An infinite unbroken run has probability zero. This measures the fifth occupied seat going back and forth. No rigid translation or magnetic, mass or species assignment follows.

## A missed answer can return

For any starting offset, let U be the native four-visit product from there. Use Y for the insertion of one order or all three, as specified. Read again after four visits using Y† U Y. For two consecutive repeats use its square. When checking after **every** visit instead, replace Y† U Y by the product of the four separate compressions. Both schedules satisfy the following bounds, with no centre condition.

| Given a first success | Same recorded order | All orders kept coherent |
|---|---:|---:|
| Successful through one sweep | > .066 | > .068 |
| Successful through two sweeps | < .380 | < .392 |

For example, for k consecutive ordered sweeps after success the probability exceeds .066ᵏ and is at most .380 raised to the number of complete two-sweep blocks. These estimates concern the specified sequence of records. They do not decide what happened in a trial measured only at the end.

To allow any intermediate breakup and reassembly, omit the middle test entirely. For Y spanning all 360 directions the eight-visit amplitude is

    Y† U² Y = (U† Y)† (U Y).

The two factors in the computation are forward and adjoint columns. The detector runs only forward. The maximum squared singular value is below .658 on N and .692 on P. For example, on P starting before D the numerical maximum rises from .382 with a middle success required to .692 without that check (rounded). The result leaves room for returns.

A corresponding limitation uses **only terminal records on fresh copies**. Write p(t) for the unconditioned Q frequency at count t. The sum of two projectors, each orthogonal onto its own subspace, has norm at most one plus their mutual overlap norm, by taking the Gram matrix of their two isometries. Apply this to Q and U†² Q U². Thus

    p(t) + p(t+8) ≤ 1 + ‖Y† U² Y‖ < 1.832.

At least one frequency must be below .916. This includes a release with no successful start assumed. The lost reading could be a sign, a layout or a split result. The inequality alone implies no physical dissociation or work threshold.

## Why the second sweep matters

An exact countercontrol gives a perfect first sweep. Denote a positive by C, the minority weak label by w and the other by v. Take the three-even ray on **CCw0CCvvCC** immediately before A, with 0 vacant. Supply its preimage under C then D as a launch immediately before C. This defines a preparation without requiring a physical inverse pulse.

Going backwards through D the vacancy occupies 3 or 4, and through C it can also occupy 5. The end pairs keep their even signs and the occupied order stays fixed. Forward C then D recovers the specified word. A can exchange w with the vacancy while the two v labels coincide. Each B exchange then stays inside a triple or moves the vacancy, keeping both ends positive. So all four visits pass the same Qα with certainty. In a numerical control, also recording the initial centre and pooling the two answers reduces the final ordered return to between .812 and .814. The coherent alternatives matter. This supplied control does not describe natural selection of a low line.

## Finite checks and errors

The receipt binds [the earlier contact record](whole_move.json) by SHA-256. Each N or P row in A,B,C,D order lists indicative maxima for Q at one sweep, two with a midway record and two without. The final row includes reverse extrema in minority order 1,2,3 and prior vacancy 4,5. Floats illustrate the calculations. The bounds use separate integer checks.

* Build an orthogonal basis from the ten alternating products on the 90 colour words, with the [unique three-even direction](collective.md#exact-results-without-a-last-count) first. Verify closure under the five adjacent swaps by integer products. Use integer square roots for their normalized entries. Keep all 2,520 layouts times five colour coordinates. On each visit exponentiate the inactive electric sum and each disjoint contact including its own squared cut. These commute because each exchange changes only its own cut.
* With F = 2⁵⁴ each local Hermitian generator entry is accurate within 5/F. The norm is at most four, dimension at most five. Degree-36 Taylor evaluation by Horner recurrence rounds each complex matrix update by at most 8/F in norm. The accumulated rounding is below 55 × 8/F by the exponential series. Add 25/F for generator error by the unitary integral bound, 4³⁷/37! for the Taylor remainder and 8/L to round each block to L = 2³⁰. This gives less than 10⁻⁸ for each block and its direct sum.
* Check complex row and column lengths at most 2 before each integer product. Cauchy bounds partial sums by 4L², within signed 64-bit range. Flooring the two components costs at most 3020/L in norm for 12,600 by 360 columns, or 510/L on the smaller squares, by the Frobenius bound. A sweep has 13 factors, with up to four extra small multiplications for the separate checks. The resulting error e is below .000045. A two-sweep product costs at most 2e + e² + 510/L.
* For each tested ceiling or floor, numerical Cholesky proposes a positive factor of the signed difference between the scaled identity and the Gram matrix. Verify the rounded factor by integer products. The maximum absolute row and column sums of its residual are below .00001. Including shifts, both product roundings and the propagated Gram error costs less than .0002 in squared probability. For example the largest free ceiling tested is .6917, the smallest ordered one-sweep floor .0663. Independent sparse propagation with the original colour basis checks the extrema and blocked-contact control.

These are bounds for the registered mathematical process, ideal matched counts and specified projective instruments. No experimental sampling precision or unconditional preparation rate is inferred.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_whole_sweep"
~~~
