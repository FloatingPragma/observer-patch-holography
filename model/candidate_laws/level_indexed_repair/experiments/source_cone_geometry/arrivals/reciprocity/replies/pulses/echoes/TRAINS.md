# Can the incoming signals time a journey between readings?

**Five cycles at 774 fit inside the journey that 197 times. The three signal counts at 197 each give too short a time for 774's proposed 2,155 proper credits** if the signals jointly measure a balanced reference time with the error allowed below. This test permits arbitrary motion between readings. Interpreting the payment streams as calibrated signals is a premise. The counts alone establish neither that premise nor proper time.

Level-indexed repair v0.1. The final law remains open. [Prediction before acquisition](TRAINS_PLAN.md) · [Reader](trains.py) · [Static reconstructions](spacing.py) · [Why sampled acceleration can miss motion](GEOMETRY.md)

## 2a · What the two observers read

On a complete Level 3 opening take the first issue of dispatch 120 as local mark zero at each observer. Learn the shortest period fitting the preceding 110 gaps with at least two copies, separately for each input. Learn the priority order from an intake with all three payments. Both receivers predict every ordered intake in the 840 withheld gaps under both priorities. The table gives rates in pulses per local gap.

| Receiver | Payer | Rate | Spread of crossing positions in one period |
|---|---|---:|---:|
| 197 | 198 | 1 | 0 |
| 197 | 220 | 20/21 | 19/20 |
| 197 | 770 | 5/8 | 4/5 |
| 774 | 769 | 1 | 0 |
| 774 | 771 | 2/3 | 1/2 |
| 774 | 773 | 52/55 | 5/4 |

The first input at each end counts every gap. The other two give the [local phase pair](README.md). These observations share the dispatch boundaries. Both priorities use the same opening hands. No frequency for other openings is estimated here.

## 2b · An integrated test that permits missed turns

Call the marks at 197 and 774 respectively \(A_i,B_j\). The books give the chains
\[
 A_i\prec B_{i+4}\prec B_{i+829}\prec A_{i+832},\qquad 0\le i\le8 .
\]
The two legs use the same seven contacts in opposite directions. The [ticket reader](geometry.py) verifies 47,012 earliest connections per priority by ordinal and payload. The windows overlap.

| Start at 197 | From 198 | From 220 | From 770 | Enclosed receipts at 774 |
|---|---:|---:|---:|---:|
| 0 through 7 | 832 | 793 | 520 | 2,155 |
| 8 | 832 | 792 | 520 | 2,155 |

Test the following physical interpretation. Use a nominal step of 433/168 credits, learned from the full local period at 197. A channel at 197 counts consecutive integer crossings of an increasing phase \(\Phi\). At the report of crossing \(n\), require \(0\le\Phi-n\le rD\), with nominal rate \(r\) from the table. An unknown constant offset is immaterial. This is a bound on **unreported phase**. An ordinary time delay would need a separate bound on instantaneous frequency to imply it.

Between two marks containing \(N\) reports,
\[
 \Delta\Phi/r < (N+1)/r+D .
\]
Indeed, start after the previous report and end before the next one. This costs a single pulse across both ends, plus the phase allowance. Starts 0 through 6 have the bracketing payments on every channel in the retained books. The last two count predictions also pass, but using the same physical bound there would require continuation past the retained edge.

Suppose some nonnegative combination of these normalized advances, with weights summing to one, is at least the proper duration of the enclosed interval. At \(D=2\), even the largest bound is
\[
 835.7 < 2155\cdot168/433,\qquad
 2155\cdot168/433-835.7=1819/4330.
\]
Thus the interpretation fails even if the weights are unknown. For the common credit to survive this test with the proposed rates and balance, the phase allowance must exceed \(10479/4330\) nominal steps. This necessary condition alone does not ensure a fit. The margin at two steps is only \(1819/1680\) credit. A change of calibration or loss of pulses can matter.

**When would balance follow?** In one Minkowski frame take steady plane signals with \(\Phi_j/r_j=t-\mathbf n_j\cdot\mathbf x+\mathrm{constant}\) and light speed one. If the convex hull of their unit directions contains zero, choose weights cancelling the directions. Their weighted advance equals the coordinate interval. It bounds every enclosed proper duration, whatever either observer did between marks. Even two opposite signals suffice. This needs the calibrated frequencies in that frame. Arrival counts do not measure directions or establish those frequencies. Three payment doors alone cannot establish three spatial dimensions. No measured propagation speed, curvature or electron energy follows.

Dropping the delay limit defeats the test. On a finite record, put each report at its chosen date and move the free origin of its steady incident train far enough into the past. Every assigned crossing can then precede its report. The finite excess can be arbitrarily large. This control allows pending pulses at the window boundaries.

## 2b · A test with one independent sky measurement

A weaker calibration requirement suffices for steady plane signals in one Minkowski chart. A receiver could measure three simultaneous frequencies and three angles **once**, without following any turns between the marks. This section derives a test from the held records. Neither physical frequencies nor sky angles were in those records.

At any common event measure frequencies \(\nu_i\) in pulses per proposed time unit and separation angles \(\theta_{ij}\) in the receiver's rest frame. Keep the table rates \(r_i\) in payer order 198, 220, 770. Require the same incident phases to have constant future null gradients across the interval. Write \(k_i\) for those gradients divided by \(r_i\). With signature \((+---)\) the invariant products are
\[
 G_{ij}=k_i\cdot k_j=\frac{\nu_i\nu_j}{r_i r_j}(1-\cos\theta_{ij}).
\]
This follows by writing \(k_i=(\nu_i/r_i)(1,\mathbf n_i)\) in that frame. The particular receiver velocity cancels. An independent time standard for measuring the frequencies is essential. The [four-direction comparison](../../../../../../flight_kinematics/README.md) instead tests the change between two instantaneous velocities.

Let \(X\) join the two marks at 197. A journey between them including the measured interval at 774 requires \(X^2\ge T^2\), where \(T=2155\cdot168/433\) under the proposed credit conversion. This follows by going to the rest frame of the displacement. Every enclosed proper duration is at most the elapsed coordinate time there. For each of the seven bracketed windows the normalized phase advances \(y_i=k_i\cdot X\) satisfy
\[
 (N_i-1)/r_i-2<y_i<(N_i+1)/r_i+2 .
\]
The lower bound uses the same endpoint argument with the roles of the previous and next crossing exchanged. For each pair alone, \(X^2\le2y_i y_j/G_{ij}\) by projection onto their timelike plane.

**All three together.** Write \(a=G_{01}, b=G_{12}, c=G_{20}\), each positive. The determinant is \(2abc\), so the three gradients span a timelike subspace. The squared length of the projection of \(X\) there is
\[
 S(y)=y^\mathsf{T}G^{-1}y
 =\frac{2y_0y_1}{a}-\frac{a}{2bc}
 \left(y_2-\frac{b y_0+c y_1}{a}\right)^2 .
\]
The orthogonal complement is spacelike. Thus \(S\) is the largest possible squared length for those projections. Positive timelike solutions point to the future because the projections are positive.

The [reader](bearings.py) takes the supremum over all three phase intervals. Check the eight corners and the maximum on each of the twelve edges, using the quadratic above with cycled labels. An interior maximum would have \(G^{-1}y=0\). Inside a face the two free components of \(G^{-1}y\) would vanish, forcing the remaining fixed projection to be zero since \(G\) has zero diagonal. Both contradict positive lower limits. Thus this finite test is exact for the three bands and one displacement. A supremum above \(T^2\) permits an interior choice for that test alone. It does not construct an entire trajectory or a signalling apparatus.

| Supplied sky with \(\nu_i=r_i\) | Supremum of \(S\) | Largest chord duration, rounded | Comparison with \(T\approx836.120\) |
|---|---:|---:|---|
| Three directions 120 degrees apart in a plane | 209384599/300 | 835.433 | Too short, although each pair permits it |
| Give the directions a common normal component 1/16, keeping unit length | 13400614336/19125 | 837.070 | The bands permit it |

For common normal component \(h\) the products are all \(3(1-h^2)/2\), so the ceiling scales by \(1/(1-h^2)\). The change of verdict occurs at \(|h|=\sqrt{1-S_{\rm planar}/T^2}\), about 0.04053. Even in the planar example, lowering all three calibration frequencies by one part in a thousand suffices to remove the exclusion at fixed phase allowances. The experiment would have to resolve this uncertainty. These examples test the instrument's sensitivity. They supply no evidence of a third direction from the payment doors.

## 2a · How much delay does the local order require?

Give each gap unit length in a rest model. Number the reports of a payer from zero, and let report \(n\) be in gap \(i\). A steady train at the learned rate would cross at offset \(n/r-i\) from the gap start, plus one adjustable phase. Its spread \(W\) is the maximum offset minus the minimum. The offsets repeat because each period carries exactly its own length times \(r\) reports. The table gives these spreads directly from the learned words.

Allow each report to follow its crossing by zero through \(D\) units. Reports must be strictly ordered inside the gap. If a stream's earliest offset after choosing its phase is \(m\), it needs
\[
 m+D>0,\qquad m+W<1 .
\]
For a stream \(a\) before \(b\), it also needs \(m_a+W_a<m_b+D\). The periods at each end are pairwise coprime. Every combination of two pulse positions occurs within one joint period, including the two extremes. These inequalities suffice. In each intake the largest lower bound through each position lies strictly below that position's upper bound. Add sufficiently small increasing increments to those lower bounds.

* With one fixed order, any ordered subsequence of \(k\) streams therefore needs \(\sum W<1+kD\). Conversely choose each \(m\) just above the maximum of \(-D\) and all preceding \(m_a+W_a-D\). Expanding the recursion gives precisely those subsequence tests. The largest lower limit is **3/8** at each receiver.
* Keeping the incident phases fixed under reversal requires both orders. Adding the two inequalities gives \(2D>W_a+W_b\). Centre each offset range on \((1-D)/2\). This works whenever these pair tests and \(W<1+D\) hold. The limit becomes **7/8** at both receivers.

The [tests](../../../../../../../test_local_returns.py) eliminate the free phases separately using actual pairs of reports. The reader constructs ordered reports with shared incident phases at \(D=8/9\). The construction supplies a possible delay. It provides no upper bound on the physical delay.

## 2b · A distance constraint and two controls

This further calculation uses the new records after the forecast. Let a cycle at 774 last **165** steps. Keep all eight stations at rest on a line in a comparison chart, with a mark every unit at each. Use one-way light travel time \(d\) between adjacent stations, and require the marked order to be exact, so unrelated marks are spacelike. Let every matched payment along the line reach the next station at light speed before the report. At each end use the three steady trains and a common allowed delay \(D\) in the two priority orders. These are supplied assumptions.

**Exactly the following open interval works for equal spacings.**
\[
 \frac5{14}<d<\min\left(\frac12,\frac{D-1/4}{2}\right).
\]

For necessity, at seven contacts the earliest directed mark advances are four and three. The two preceding differences sum to five, regardless of synchronization. Each must be less than \(7d\). Adjacent marks permit a round trip in one gap, giving \(2d<1\). In the ordinary priority at 774 the reply from 769 precedes every report from 773 in the gap. It comes after two flights from the opening mark through 769. Thus every report from 773 lies inside \((2d,1)\). Its incident spread \(5/4\) forces \(5/4<1-2d+D\).

For sufficiency, date mark \(i\) at address \(u\) by \(i+(u\bmod2)/2\). Move only 769 earlier by \(1/2-d-\eta\) for small positive \(\eta\). At separation \(h\) contacts the earliest difference was \(h/2\) and its predecessor \(h/2-1\). The shift is smaller than \(1/2-d\). Pairs involving 769 have \(h\le6\), so \(hd\) remains strictly between the two differences since \(d>5/14\). The other pairs keep the required order as well.

Issue each triple in order with spacing much smaller than \(\eta\). The spine input then reaches 774 at an offset \(H\) just above \(2d\), and reaches 197 just above \(1/2+d\). Schedule each endpoint intake inside \((H,1)\). Keep the spine crossing fixed at \(H\). Centre the other two offset ranges on \((H+1-D)/2\). At either end \(W<1-H+D\) and the two spreads sum to \(7/4<2D\). Every variable crossing can be reported inside the window in either order with respect to the other. The spine report can also go first or last, since \(H+D>1\). At every relay the incident spine payments arrive before the next mark, leaving room to report the whole intake in order. External issue dates are unconstrained. The construction covers the retained marks, the contacts along the line and the two local instruments.

* At \(D=1\) the interval is \((5/14,3/8)\). The [explicit construction](spacing.py) uses \(d=4/11\).
* At \(D=8/9\) no common spacing works. Keeping this same delay but letting the first six distances be \(2/5\) and the last \(3/10\) works. The reader checks both constructions against the original orders, including every issue slot and matching receipt along the line. The first-issue comparisons use the [shortest route](BOUNDS.md).

Thus even under this interpretation the records constrain the trade between range and handling. Selecting one physical distance requires independent timing or ranging information. The clock rates per receipt in these controls differ between observers.

## 1 · Replay

Complete Level 3, placement one, seed 59183, both receiver priorities. Of 33,150 units, the [reserve rule](settle.py) allocates 30,752 and the remaining 2,398 go to 0. Both native traversals settle with matching fingerprints for each priority. The [books](trains.json.gz) have SHA-256 `81aa242315a96d1125d853d569f3ecadb51f4e073ce2e83b1a1d131f4c07f700`. Run `python -IB longer.py --trains` here with the native dependencies. Run `python -IBS trains.py` and `python -IBS spacing.py` for the two readings with the standard library.
