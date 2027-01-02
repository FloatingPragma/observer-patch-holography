# How does a clock at 19 constrain the pace of readings at 8?

**2a and 2b · OW-26 and OW-27 · bounded Level 202, opening 1486.** A clock calibration on two exposures requires a factor greater than **9.70** between two mean gaps at a third observer. It also sets a lower limit on the acceleration term due to a covered quantum memory in a proposed spherical description. Both tests use the same 39 readings and the longer interval that contains them. The clock and physical source assumptions are still open.

[Preparation and alternative geometries](shells/README.md) · [Signed books](shells/records.json.gz) · [Replay](past_93.py) · [Local release theorem](RELEASE_19.md)

## When can a third observer tell the histories apart?

Use command zero, zero shift and route, thresholds 113 and 118. After the first clearance admit X at 3 and 1040−X at 10 together, with X equal to 312 or 728. Compare each priority separately. Count entries and receipts from one on each book after the cut. Match transfers by directed ordinal. The question here concerns the signed payment history. A donor told its grant can already distinguish the preparations.

Through their respective **93rd receipts**, observers 19 and 40 have identical payment pasts across the two trials. This includes every intervening station's entries required by local order and matched transfers, even if they will be available only on later comparison.

To verify this, start with the common byte prefix of each book. If a receipt's matching issue is outside the retained prefixes, remove that receipt and every later entry in its book. Repeat until stable. No identical past closed under predecessors can include an entry cut in this procedure, by induction. The remaining prefixes are themselves such a past. At 19 and 40 each has 186 entries, a receipt followed by an issue 93 times.

At receipt **94** the two histories differ. For either endpoint, its entry 187 matches the relay's issue at entry 560. Relay entry 559 is its 203rd receipt from the indicated donor. Compare the donor's count of receipts at that issue.

| Endpoint | Relay | Donor | X = 312 | X = 728 |
|---|---|---|---:|---:|
| 19 | 8 | 3 | 296 | 295 |
| 40 | 23 | 10 | 295 | 296 |

The local [payment and mark rule](../../SPEC.md) gives the endpoint no copy of that donor count in its incoming payment. Its latest carried peer mark, measured from the cut and floored at zero, first differs at receipt **96**. Thus a later comparison gains two receipts over this local signal. A timing rule using subsequent payments, a grant log or a separately measured phase can differ even earlier.

## An interval test with no assumed dates for the receipts

Use the alternating enclosures of the [two-station experiment](shells/FRONTS.md#which-clocks-fail). Assume that each endpoint gives the same elapsed reading to two identical signed payment pasts on the same starting preparation of its clock. Allow dependence on the entire past. Assume a stationary duration ratio $R_X$ of 19 to 40 on each exposure, with positive transit times. The [square-root assignment](shells/README.md#a-test-of-the-clocks) for full exposures implies
$$
 q=R_{728}/R_{312}=\sqrt{(180/132)/(132/180)}=15/11 .
$$
Station gains and origins are free. Only the ratio q enters. The same reasoning applies to independently measured ratios.

Write $u[i]$ for receipt i at u. To enclose a 40 interval inside a 19 interval, take the first 40 receipt whose past includes the left endpoint and the last 40 receipt in the past of the right endpoint. Use X = 728. Exchange roles and use X = 312 on the way back. The first two steps give
$$
 19[2,92]\supset 40[3,91]\supset 19[5,89].
$$
The outer duration at 19 exceeds $R_{728}$ times the middle duration at 40. In the other trial the same middle duration exceeds the inner duration at 19 divided by $R_{312}$. The two endpoint histories agree as required at every step. Each pair therefore costs a factor greater than q. After **12 pairs** the result is
$$
 T=\Delta_{19}(2,92)>M d,\qquad d=\Delta_{19}(38,56),\qquad M=q^{12}>41.34 .
$$
The replay independently checks the companion chain from 40[1,93] to 40[45,49] in 15 pairs. These are retrospective comparisons. No two observers have to see the same clock reading.

**Precision and control.** If the same local interval can change by at most a factor c in either direction between trials, use $M=(q_{\min}/c^2)^{12}$ with a certified lower bound on q. There are twelve transfers of a 40 interval between trials and twelve transfers of a 19 interval, counting the return to the chosen trial. Include any departure from stationary rate conversion in the one-way inequalities. For comparison, assigning each local receipt i the date i plus its latest opposite mark preserves the measured order. On a crossing, one count advances strictly and the other cannot fall. This gives $T/d=5$ on both trials. It uses equal rates with free waits and has no square-root pricing. A measured ratio below the required bound would eliminate the joint assumptions of that pricing test.

## What 8 would have to measure

At 8 take the last receipt before each issue run. This cut is identified on reconciliation. Number the selected cuts starting at one. Read a single bit at each cut, asking whether the last two entries were both receipts. No cut splits a group of incoming payments.

| Cuts at 8 | Local entries at 8 | Compared with 19 |
|---|---|---|
| 4 to 200 | 7 to 550 | Cover T |
| 83 to 121 | 226 to 331 | Inside d |

Indeed 8's entry 8 pays 19 at receipt 2. After receipt 92, 19's entry 184 pays 8 at entry 549 or 550. After receipt 38, 19's entry 76 pays 8 at 225 or 226. Entry 332 at 8 pays 19 at receipt 56. The two choices of incoming position reflect priority.

Express the 196 gaps of the covering sequence in 19's time units on a proposed common stationary comparison. If 8 has a constant rate relative to 19, the following ratio is directly checkable in 8's own units. Write I for the sum of the 38 central gaps and O for the sum of the other 158. Since $O+I\ge T$ and $I\le d$,
$$
 \frac{O/158}{I/38}>\frac{38(M-1)}{158}>9.70 .
$$
The last number uses the exact clock hypothesis. A varying rate at 8 requires an independent conversion of the gaps. An observer who measures equal gaps in local units can instead test the required variation of that conversion.

## A local release with the same 39 readings

The 39 central answers have **23 changes** in each trial under both priorities. The control question “was 3 the last payer?” has 23 changes under ordinary priority and **none** under reversed priority. The two questions use the same cuts.

Require one faithful passive physical instrument for the two-receipt question, with no clock label supplied to the detector. Establish the physical sampling cuts and the answers on identically prepared undisturbed copies. The signed comparison determines the target answers. It supplies neither the readout dynamics nor the sampling apparatus.

For certain answers in a closed autonomous quantum description including the controls, each of the 23 disjoint change intervals costs at least $\pi/2$ in action divided by $\hbar$ by the [orthogonality bound](RELEASE_19.md). For general readout errors or driving use that theorem separately on each change interval, with its own outcome overlap and measured drive comparison. Sum the resulting lower bounds to obtain $\alpha$ on d. Nonnegative excitation on the rest of d suffices. Only the autonomous certain case gives $\alpha=23\pi/2$ here.

Use [the radial hypotheses, measurements and source coverage](RELEASE_19.md#from-the-same-interval-to-acceleration-at-19) **on d**. With $g$ the signed inward initial acceleration of a probe released at rest at 19, the resulting prediction is
$$
 \left\langle g-\frac{4\pi G p_*-\Omega+h^2}{h}\right\rangle_d
 \ \ge\ \frac{3\Omega\eta G\hbar\,\alpha}{d}
 \ \ge\ \frac{3\Omega\eta G\hbar\,M\alpha}{T}.
$$
Here $\Omega$ is intrinsic spherical curvature, h the proper radial derivative of log areal radius, $p_*$ a pressure floor and $\eta$ the independently covered fraction of the excitation. Average initial readings from separate releases over the **short** interval. In the autonomous certain case $23M>950.84$. This multiplier comes from 23 changes and a bound on duration. It counts no additional changes. Coverage or averaging established only on T cannot be substituted. A calibrated T, physical identification of the memory and source, rulers, pressure, independent G and the spherical Einstein balances remain premises. No measured force or benchmark grade follows from the payment books alone.

Run `python3 -IBS past_93.py` here. The checks use only the earlier signed books. The duration, action and release implications are analytic.
