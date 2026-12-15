# Can the receiver establish the sign of its own work?

**Yes.** Two measurements on a blank contact fix the signed price difference in exchange units. The same two measurements on the outgoing receiver give its work before the next guide visit. They resolve opposite coupler settings even when the receiver position and the guide's split frequency agree.

[Independent checks](test_receiver_scale.py) · [Coupler and position records](matched_receiver.md) · [Transfer and odd measurements](../row_23/pair_kick.md) · [Angular scale](../row_23/turn_scale.md)

## 2a · Calibrate the receiver separately

Repeat the [matched experiment](matched_receiver.md#one-local-exchange) on the N and P mobile guides. Use Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. After A and B, two continuing records including waits, couple the right end 1557806850–1557806862 to its replica R immediately before C. The parked companion, exterior, signed inventory, electric writes and matching are unchanged. The launches, replica, matching of clocks, orientation coupler and coherent sign analyser are supplied. These are calculated follow-ups.

Write CL and LC for colour then lower and the reverse, including their matching cuts. Assume the isolated contact generator is a scalar plus δZ−gX, with Z positive on CL, X exchanging the two orientations with their writes and g positive. Start the independent replica at CL. Let it complete one isolated visit. On fresh copies measure the LC frequency b and the odd frequency u for X. Conservation of this one generator gives

    δ = δ(1−2b) − g(1−2u),     λ = 2δ/g = (2u−1)/b.

The native isolated contact gives b=.499761431 and u=.523567260, hence λ=.094314040. Starting at LC and naming CL as the reversed orientation leaves b fixed and changes u to 1−u. One position comparison cannot resolve the sign. An unread orientation mark before the odd measurement would give u=1/2 and predict two-visit transfer 4b(1−b), missing the [independent blank result](matched_receiver.json) by more than .0022.

If h=√(1+λ²/4), then b=sin²(gh)/h². Choosing the short branch gives g=asin(h√b)/h = π/4 to numerical precision. The same two rates admit π/h−g as well. With the [separate rotation calibration](../row_23/turn_scale.md) transferred under the common coefficient assumption, g is within .0000001 of π/4 in the tested range. Since the CL and LC squared cuts differ by eight, the inferred electric coefficient is gλ/8 = 1/108 to numerical precision. This is a same-law check with a signed receiver reading.

## Read the loss at one stop

Now start R at CL and apply the [orientation coupler](matched_receiver.md#one-local-exchange) at angle t. Before either system moves further, measure LC frequency p and odd frequency u′ on separate unfiltered trials of R. Its mean loss into the guide, in angular units at this matching, is

    W/g = λp + 1−2u′.

This follows by subtracting the two receiver means. It requires no guide price and allows correlations between R and the guide. The coupler commutes with the sum of the active generators. This separate fact identifies the loss with the guide's immediate gain. The new reading agrees with the independently recorded gain within 3 × 10⁻⁹ and the [three-position receiver inference](matched_receiver.md#read-r-from-sharp-positions) within .000002 on all 24 settings, before calibration allowances.

| Line one | p, either sign | u′ at +π/16 | u′ at −π/16 | W at +π/16 | W at −π/16 |
|---|---:|---:|---:|---:|---:|
| N | .005727573 | .503547311 | .489970847 | −.005148 | .016178 |
| P | .007425010 | .502682355 | .487768937 | −.003663 | .019763 |

The [two outgoing amplitudes](matched_receiver.md#a-sign-control-with-the-same-separation-rate) imply that p and the guide's probability of **any contiguous singlet cut** are even in t for every input. Hence the loss difference between the negative and positive pulses is twice g times the difference of the odd frequencies in the opposite order. On **every mixture or superposition of the two low lines** before C the checks give

| Bound with allowances | N | P |
|---|---:|---:|
| W at whole orientation exchange, π/2 | > .1075 | > .0851 |
| W at −π/16 | > .0109 | > .0074 |
| W(−π/16) − W(+π/16) | > .0135 | > .0007 |

On N the positive pulse always gives W below −.0024. On P it can give either sign, below −.0036 on line one and above .0071 on line two. This distinction prevents transferring the sign reversal from one preparation to the whole P family.

## Precision and scope

Allow absolute errors f=.000001 per blank frequency, e=.00002 per outgoing rate including preparation, and .0000001 on g. The error in λ is at most (2+|λ|) f/(b−f) < .0000043. Expand W using the nominal g and the perturbed p bounded by one. The worst loss error per setting is below .000037. For a pulse difference the p term cancels and the rate error is at most 4ge, plus .0000002 for the scale. The four settings are each low line and their equal combinations with phases 1 and i. For readings a,b,c,d the extremes are the mean m=(a+b)/2 plus or minus the length of (a−m,c−m,d−m). Each error costs less than four times its per-setting bound in those extremes. These are required sensitivities.

The result prices one active contact transfer. It does not include the work of building or switching the coupler, later changes of matching, or the cost of forcing a [certain division across a vacancy](split_action.md). No dissociation energy or absolute rest mass follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_receiver_scale"
~~~
