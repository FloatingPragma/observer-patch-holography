# Can two store readings detect a touching triple?

**Yes, at the 5581-rung price.** After fourteen unobserved writes, two binary readings of the supplier alone certify both touching and open layouts in the first hit. At every age the chance of an opening **and** a full refund, averaged over two neighbouring sweep stops on fresh copies, is below .652. The opening may be as small as one vacant place or as large as either wall allows.

[Calculation](return_window.py) · [Receipt](return_window.json) · [Independent checks](test_return_window.py)

## 2a · Two ways to read the same release

Repeat [the sharp-store flight](translated_price.md). On Level 202 at radius 7,904 use release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557806667, 1557806666, 1557806669 release labels 1,2,5 at 220…222, charges +1,+1,−3 in thirds. Keep [the N or P parking](work_order.md#2a--three-live-stocks-from-each-inventory), entering field −3 and 445 links on 4…449. Count aligned continuing writes including waits from just after G. The simulated follow-up supplies alignment, horizon, preparation and the [compensated conserving switches](spread_bank.md#how-the-instrument-pays). One rung is 1/108 radian per write. Total 17581 covers every intermediate level. A **hit** is the store back at its initial 12000, or full active G price 5581.

* **Unmonitored flight.** At any G and the next G, seven writes later, stop different copies. Read the store and the occupied places. At a hit the charge layout and the store answer are compatible. Touching means three consecutive occupied places. Every other layout is open, including one departing stock beside a pair. Average the two all-attempt frequencies of hit and open. The .652 bound also holds on any even run of consecutive G appointments. For hits alone the ceiling is .678.
* **Diagnostic continuation.** First ask for a hit at the chosen G, with no earlier observation. Record its rate p. Keep the whole yes subspace coherent. Continue one sweep and ask again. Record the joint rate j per initial attempt. Let c be the chance of a hit and touching at the **first** stop. Then

      .125769 c ≤ j ≤ .126712 c + .09218 (p−c).

At G14 the rates are p=.003377052 and j=.000337126. With absolute uncertainty .000010 on each, the store alone gives **c>.00043 and p−c>.00060**. The direct position comparison gives c=.002447574. The second reading tests the first layout statistically. Its joint probability differs from the unmonitored G21 hit rate .003465093. The flight up to G14 is the same in both experiments.

**Control.** Start at G with the same labels, price and colour order at 70,71,142 (1557806967, 1557806966, 1557806243). Both launches start with p=1. At the first repeat the separated preparation gives .062725654 against .125769887 on the touching launch. A single sharp starting price cannot distinguish them.

**Store alone on unmonitored copies.** Let p and q be the first and next G hit rates on separate copies. Put

    a = max(0, √(pq) − √((1−p)(1−q))),
    f = max(0, (a²−.09218)/(.126712−.09218)).

The two hit-and-touching probabilities are at least pf and qf. On the touching launch at G0 and G7, even allowing .000010 absolute error on each rate, these exceed .91 and .114 respectively. This version needs large hit rates. It gives zero on the separated control and on the actual G14 and G21 rates.

## 1 · Why two readings work

Write U for one full A…G sweep. In the fixed-total switch embedding, a bank hit acts on the free material coordinates as the G price projection P. G acts only on 45–46. For a pair of different words with electric sums differing by d≥0 rungs the two eigenvalues relative to the lower sum are

    d/2 + 27π ± √((27π)² + d²/4).

The possible nonzero d are 3,5,9,11,15,21,24,27,32 from a vacancy hop or a C,L interchange. Every such eigenvalue is more than .14 from an integer. Two positives have d=0 and only their even component has the integer electric price. Thus P lies inside the 5581 electric slice and preserves touching and opening separately. A .07-rung acceptance radius tolerates absolute errors below .07 on the level difference. Measurement disturbance within the yes space requires a separate check.

For ordered locations x,y,z the electric sum is 5601 plus the dot product of (x−221,y−221,z−221) with (−27,11,9), (5,−21,9) or (5,3,−15) in LCC, CLC or CCL order [from the cut sums](fringe_gap.md). Solve for y. In this slice exactly two charge layouts touch, CCL at 220…222 and LCC at 228…230. The remaining 4868 are open.

Each link acts once. Track the two positive places in sorted order and the negative place separately. Each place can only travel in one direction in a sweep, since reversing would reuse an edge. Its destination therefore fixes every crossing. At a shared turn both tracks must cross or both stay. A C,C meeting acts by a unitary on the colours while the sorted positions stay fixed. The [tests](test_return_window.py) separately recover every same-price transition from the required change in net charge through each cut.

**Touching.** In the compressed sweep each touching layout links only to itself, with three unequal-charge stays. Their squared moduli multiply to .125769887 and .126711231 respectively. The absolute detunings are (5,15,24) and (27,9,32). For g=π/4, h²=g²+(d/216)², the stay probability is 1−(g sin(h)/h)².

**Open.** On each unequal turn both amplitude moduli are below 89/125 by interval arithmetic. Form a nonnegative matrix M on the open layouts, with entry (89/125)ⁿ for each of the 6024 allowed paths with n unequal turns, zero otherwise. Each block norm is bounded by this entry even with unresolved colours. For B=MᵀM and v=B²1>0, integer arithmetic with a common denominator gives max (Bv)ᵢ/vᵢ ≤ .092176160. Conjugating B by the diagonal of v bounds its spectral radius by this row sum. This proves the .09218 squared norm ceiling also after restricting both ends to the actual bank projection.

Consequently j=‖PUP x‖² on the free input x at first readout obeys the stated bounds, including mixtures by linearity. For the unmonitored comparison let Q project onto an open hit. The two probabilities sum to at most 1+‖QUQ‖, by taking the block Gram matrix of the two maps Q and QU. Its diagonal blocks are Q and its off-diagonal blocks have norm below √.09218. Using P instead gives 1+√.126712 as an upper bound. These are uniform in the previous number of sweeps and require no intermediate marks.

For the store-only lower bound purify x. The normalized projections of x by P and U†PU have overlap modulus at least a by splitting off their components along x. Hence ‖PUP x‖²≥pa². Apply the diagnostic inequality, then reverse U for the second bound since the same block norms hold for the adjoint. Zero rates give the trivial bound.

This distinguishes return probabilities at the same price. It leaves breakup at other prices, peak borrowing, uninterrupted survival, binding versus finite-guide recurrence and rest energies of the full N and P groups open. The [OW-04 scope](../row_04/SCOPE.md) is unchanged. The stops were selected after exploration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.return_window"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_window"
~~~
