# Can waiting erase the evidence of a split?

**The source can determine the share sent to its partner at every positive
integer wait.** Use two matched lengths of wait, one update apart. Compare
the two links at the source after the return. Divide by an intact delivery
run on the same schedule. This works for arbitrary real shares in exact
arithmetic on any finite native chart with the tested local neighbourhood.
An immediate return alone erases the distinction.

[Plan](DELAY_PLAN.md) · [Readings](delay.json) · [Native operations](delay.mjs)
· [Decoder](delay.py) · [Checks and failing controls](test_delay.py)
· [Lean composition](AllWait.lean)

## The observer comparison

At footprint 79044661257994, A (1553752664) and H (1553752688) can
perform the strict repair either before or after A lends its stock
to B (1553752667) and takes it back. Use the same opening and
[local geometry](README.md) as the three-reading test. Only the
placement of the field updates changes. Match the two schedules on
separate copies by H's final product and retain both coin outcomes.
Assume a fixed sharp response for each H product across both orders and
adjacent waits. If that response varies between copies, the ratio need
not identify a single share. The participants compare after closing the
route.

* **Early.** Start with the double at A. Repair with vacant H, exchange
  with vacant B, wait n field updates, reverse the exchange and hold.
* **Late.** Hold, exchange the double with B, wait n updates, reverse
  the exchange and repair with H.
* **Reference.** Run both orders with a full exchange with H in place
  of repair. In the early order the two A–B exchanges now move vacancies.

All waits count applications of the declared face step on matched
copies. No observer needs a universal time or a duration in seconds.
The archive supplies the geometry and source of the delivery. Deferral,
holds, the comparison schedule and calibration are supplied experiments.
The release is `20261203-electric-seams-v1`, Level 202 radius 7,904,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

After closing, A subtracts its outward reading towards B from its
outward reading towards H, then subtracts the late result from the early.
Call this number Dₙ. The peers verify opposite signs. Use the identical
subtraction on the intact reference, giving Rₙ. The local result is

    fraction sent to H = (Dₙ + Dₙ₋₁) / (Rₙ + Rₙ₋₁),     n ≥ 1.

| Comparison in e/3 units | D₀ | D₁ | D₂ | Fraction at n = 1 and 2 |
| --- | ---: | ---: | ---: | ---: |
| Intact reference R | 0 | −2 | −40/9 | 1 |
| H receives product 4 | 0 | 0 | 0 | 0 |
| H receives product 5 | 0 | −2 | −40/9 | 1 |
| Equal halves on the real field | 0 | −1 | −20/9 | ½ |

Both matched product rows have total weight ½ across the two coin
outcomes. The receiver uses no list of allowed amounts. The two
calibrations give a positive number needed for **all** waits below.
The [independent delayed-order study](../../row_02/catalogue_balance/SUPPLIER.md)
agrees on every overlapping terminal report at waits zero and one.
A nonzero common opening leaves these differences fixed. The same
decoder gives ¼, ¾, −½ and 3/2 in the changed-write controls. Copying
only the mean of the two product rows would lose the distinction.

## How two small measurements settle all positive waits

Let v be +1 on A→H, −1 on A→B and zero elsewhere. Let S be the outward
write for sending the intact double into a vacancy, here +3. If x goes
to H the remaining write is S − x by local balance. In the early order
the two writes before waiting are (x, S − x). In the late order they
are (0, S). Thus the opening difference is xv. Closing adds exactly
−xv, irrespective of the incident field. The return uses the
[registered exchange](../../../SPEC.md#electric-seams) on the same sharp
stock. No other writes differ. The following proof concerns this pair
of operations. The [timed inverse](README.md) separately checks a return
without assuming its size.

Write C for signed edge-by-face incidence, A_F for diagonal face area
and P = C A_F⁻¹ Cᵀ / 9. The common magnetic opening cancels. Eliminating
the magnetic difference in the [step](GUARD.md) gives the polynomials

    p₀(t) = 1,   p₁(t) = 1 − t,
    pₙ₊₂(t) = (2 − t) pₙ₊₁(t) − pₙ(t).

After closure the difference is x(pₙ(P) − I)v. Consequently
Dₙ = x vᵀ(pₙ(P) − I)v. For Rₙ substitute S for x. A common meter
gain cancels from the ratio. All that remains is to prove its
denominator cannot vanish.

1. **Which modes are present?** For a complete trivalent chart,
   [area_weighted_identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L191)
   gives CᵀC ≤ 9 A_F. Thus 0 ≤ P ≤ I by taking the squared singular
   values of C (A_F)^(−1/2) / 3. The spectral theorem gives real eigenvalues
   tᵢ in [0,1] and nonnegative weights wᵢ equal to the squared
   projections of v. The two reference readings give

       Σ wᵢ tᵢ(1−tᵢ) = vᵀ(P−P²)v = (2R₁−R₂)/S = 4/27 > 0.

   So at least one positive weight has 0 < tᵢ < 1. The three incident
   hexagons give Cᵀv = (2, −1, −1) on their support. Across the full
   rims the magnitudes of Pv are twice 1/3, four times 2/9 and eight
   times 1/9. Thus vᵀPv = 2/3 and ‖Pv‖² = 14/27 independently.
   Only these rims enter the two reference readings. We never evolve
   a truncated chart for an indefinite wait.

2. **Why can that mode never return exactly?** For n > 0 the polynomial
   (−1)ⁿ(pₙ(t) − 1) is monic with integer coefficients by the recurrence.
   A mode with pₙ(t) = 1 would therefore be an algebraic integer.
   [MonicWait.lean](MonicWait.lean) proves this step. Every entry of P
   is rational since areas count corners in sixths. The monic minimal
   polynomial of t over the rationals divides the characteristic
   polynomial of P. Its roots therefore all lie in [0,1]. For an
   algebraic integer it has integer coefficients by Gauss's lemma.
   Its constant term is nonzero by irreducibility since t ≠ 0.
   Its absolute value is the product of these roots, strictly below one
   because one factor is t < 1. This is impossible.
   [Conjugates.lean](Conjugates.lean) checks the product argument
   given that factorization.

3. **Why can different modes never cancel locally?** For a = pₙ₋₁(t)
   and b = pₙ(t) the recurrence preserves (a−b)² + tab = t. Rearranging,

       t [4 − (a+b)²] = (4−t)(a−b)².

   If t = 0 both values stay one. Otherwise a+b ≤ 2 with equality
   only when a = b = 1. Each term wᵢ(a+b−2) is nonpositive and
   the interior mode contributes strictly negatively. Thus Dₙ + Dₙ₋₁
   is zero exactly at x = 0 and otherwise has sign opposite x.
   [LocalWait.lean](LocalWait.lean) checks the identity and finite sum.
   [AllWait.lean](AllWait.lean) combines these implications given the
   spectral bounds, positive moment and factorization above, and proves
   the calibration ratio. The reduction from the field chart to those
   hypotheses is the mathematical argument here.

If A also receives the three adjoining magnetic face readings, one
terminal comparison suffices. Write ΔE, ΔB for the terminal differences.
Closing leaves the magnetic readings unchanged. The last electric increment was CΔB/3.
Thus vᵀ(2ΔE − CΔB/3) gives the same sum as the two electric comparisons.
This alternative assumes access to the magnetic readings on matched copies.

## Checks that matter

Waiting zero steps makes both orders identical at closure for every
fraction. A pure t = 1 response makes the paired test blind again after
six steps. Without rationality a single mode t = (3−√5)/2 has a positive
moment and returns after ten. The [exact tests](test_delay.py) check
both failures as scalar controls. Neither is a claim about the tested
neighbourhood.

There is no uniform experimental resolution claim. For measured sums
U and V with respective error bounds δ and η, require |V| > η.
The error in U/V is at most (δ + |U/V|η)/(|V| − η).
Each sum uses eight signed link readings so an error ε on each contributes
at most 8ε. At n = 1 the reference magnitude is 2 and the equal split
differs from each endpoint by 1 in the numerator. For an exact reference
an error strictly below 1/16 per link separates these choices. For the
moment, with exact S, errors on R₁ and R₂ propagate with weights 2/S
and 1/S. Later exact readings can approach silence. For each mode write
cos θ = 1 − t/2. The recurrence gives a+b = 2 cos(nθ). Partition
the finite product of phase circles into small equal boxes. Two of
sufficiently many successive joint phase vectors fall in the same box.
Subtracting their indices gives a positive wait with all angles close
to zero modulo a turn. The strictly nonzero response then approaches
zero as the boxes shrink.

This removes a timing loophole on the stated release. The measured
endpoint shares remain distinguishable at any positive wait in ideal
arithmetic. The [electrical producer](../catalogue_echo/PRODUCER.md)
chooses the transfers before the field evolves. The same argument
recovers every fractional assignment if supplied instead. It leaves
the independent selection of the whole unit open.

From the research repository root, with the Collider checkout alongside,
run the following. The [mounted replay](README.md) checks the chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.single_listener
python3 -B -m "$m.delay"
python3 -B -m pytest --import-mode=importlib -q model/candidate_laws/reciprocal_seam/openwave/row_01/single_listener
cd Lean
lake env python3 -B ../model/candidate_laws/reciprocal_seam/openwave/row_01/single_listener/verify_wait.py
~~~
