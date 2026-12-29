# How forming the source changes the measured radial motion

At 24 grants per survey buyer, forming the C3 source increases the job’s **first outward displacement** by 0.02381076 work units and decreases its **second outward displacement** by 0.00602702, compared with vacant C. These are differences of measured lengths. For any matched positive leg durations, the change in mean radial velocity is more inward on C3, although both C3 displacements point *outward*. At 96 grants the timing of the two legs can reverse that source-minus-vacant result.

Observer 20 releases one payable job. On both preparations the signed transfers are byte-identical. Station 20 issues at its own receipt count 0, station 115 receives and then issues at 115[1], and station 124 receives at 124[1]. No new grant intervenes.

| Preparation | Survey dose | Squared work ranges to C at 20, 115 and 124 | Changes of work **length** on successive legs |
|---|---:|---|---|
| C holds one unit | 96 | (402, 424, 423) / 288 | Increase, decrease |
| C vacant | 96 | (404, 425, 423) / 288 | Increase, decrease |
| C holds one unit | 24 | (96, 100, 101) / 72 | Increase, increase |
| C vacant | 24 | (97, 97, 99) / 72 | Unchanged, increase |

**What was measured.** C3 funds C’s donor with three grants. The blank funds no donor. Both start from the same preparation containing A. At each of the three actual cuts, independent witnessed bids give the next-job prices at (B,C) of (2,1) on C3 and (2,2) on the blank. On a settled register these prices distinguish one stored unit from a vacancy. Neither B nor C issues or receives on the two flight legs. In particular, removing the deposited unit at C still permits the inward turn at dose 96. The two preparations can differ elsewhere as a result of forming that deposit.

The eleven survey buyers act on separate copies of each of those three cuts, immediately after admitting the release grant, after the first payment, and after the second. At a given dose and preparation their entire bilateral work-distance matrix agrees across all three cuts. This equality is checked from purchases minus a no-survey continuation and suffices to treat that ruler as fixed at the three sampled events. The comparison uses the original paired books from the 14- and 18-wide Level 202 patches. It does not rely on other in-flight surveys or on continuously moving a ruler through the intervals. [Native acquisition and ruler](../README.md) · [Independent job bids](../../carrier/README.md)

**Comparing the two preparations.** Write \(A\) and \(B\) for the C3-minus-blank differences in the first and second outward displacement, formed from the square roots in the table. With respective leg durations \(u,v>0\) matched across preparations, the source-minus-blank change in successive mean velocities is \(B/v-A/u\).

* At 24 grants, \(A=+0.0238107636\) and \(B=-0.0060270185\) (rounded). The differential is negative for every matched dating. In fact the first-leg durations can be completely independent, since the first blank displacement is zero. Write \(v_C,v_b\) for the respective second-leg durations. The sign is strictly negative for **all** positive first-leg durations whenever
  \[
  \frac{v_C}{v_b}\ \ge\ \frac{\sqrt{101}-10}{\sqrt{99}-\sqrt{97}}
       \in (0.4937370322,0.4937370324).
  \]
  In particular it suffices that the C3 second leg lasts at least half as long as the blank second leg. Below the exact threshold either differential sign is possible by changing the positive C3 first-leg duration.
* At 96 grants, \(A\approx+0.0015052972\) and \(B\approx+0.0014299965\). For matched durations the differential is negative if \(v/u>B/A\), positive if \(v/u<B/A\), and zero at equality. The exact-square-root bounds give \(0.9499762296<B/A<0.9499762297\). In particular, equal leg durations give a negative change.

The signed payments identify matching events. They supply no inter-arm calibration of the durations or SI length scale. A probe following matched, twice differentiable C3 and blank work-range histories with the same leg durations would have \(T^2(r_C-r_b)''<-0.107593\) somewhere at dose 24, using \(T=u+v\) and the divided-difference bound below. This conditional reading concerns the source-formation intervention and this ruler. It does not isolate a gravity-induced acceleration.

**What follows without a steady clock.** Let \(r_k\) be the *square root* of the measured squared range and \(u,v>0\) any assigned durations for the two successive legs. The observed comparison of mean radial velocities is
\[
\Delta\bar v=\frac{r_2-r_1}{v}-\frac{r_1-r_0}{u}.
\]
At 96 grants it is strictly negative on both preparations. This inward turn persists with C vacant. On that very same vacant flight, at 24 grants the velocity change is strictly positive. Changing the ruler dose therefore reverses the sign even without assuming equal clock periods. At 24 on C3, both leg displacements are positive, so choosing their relative durations can give either sign or zero.

If a twice differentiable range history interpolates the three measurements, there is an instant with \(r''=2\Delta\bar v/(u+v)\). With \(T=u+v\), a strict middle maximum gives
\[
-T^2r''=2T\left(\frac{r_1-r_0}{u}+\frac{r_1-r_2}{v}\right)
\ge 2\left(\sqrt{r_1-r_0}+\sqrt{r_1-r_2}\right)^2.
\]
Thus \(T^2r''<-0.093689\) on C3 and \(<-0.103812\) on the blank at 96 grants, in work-length units. For the blank at 24, \(T^2r''=2T(r_2-r_1)/v>0.023809\). These bounds refer to some instant on each interpolated history. The local receipts above establish ordering. No travelling proper clock or total proper duration \(T\) was measured.

**A separate ordinal check.** At dose 96 the C3-minus-blank differences of the *squared* ranges are \((-2,-1,0)/288\). Both have the same ordinal second difference \((q_0-2q_1+q_2)=-23/288\), where \(q_k=r_k^2\). This equality uses equally spaced entry indices. It does not establish equal elapsed times, equal accelerations, or a gravitational source response. Identifying a released material probe, its initially resting frame, and a calibrated areal radius remains necessary for the exterior gravity comparison.

The two preparations have [identical timing journals on the original flight](clock/README.md). Any common rule that assigns positive durations from these three journals therefore infers matched durations. Observer 25 can distinguish the source using a separate paid echo.

On the same cuts the [384-grant survey and all-dose bound](../dose_limit/README.md) identify which displacements survive on increasing this ruler’s budget.

Run `python3 -ISB read.py` in this directory to check the two signed legs, all three source bids and work surveys per preparation, and the rational bounds.
