# What does moving one grant predict at three stations?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** Move one unit at 10 from the start of a service sequence to its clearance. **Observer 8 issues to 3 before receiving from 3. With early payment it receives first.** Observer 40 has exactly the same signed record in the two trials. Under a common physical operation, autonomous evolution between interventions and the independent mass and optical tests below, one of the two trials must give a minimum release acceleration at 19 in units fixed by 40's clock. This route uses the order comparison alone. It requires neither an interference measurement nor a price per grant.

[Signed books](../phase_marks/delay_trials.json.gz) · [Acquisition](../phase_marks/acquire_delay.py) · [Replay](source_windows.py) · [Another reversal](../phase_marks/CATCH_UP.md)

**Earlier decision.** [19's receipts 8 and 10](RELEASE_19.md) bracket the answer at 8 in each arm before the delayed admission. A local test with a different set of ruler and pressure measurements dispenses with the common grant operation and the optical pilot.

## The three reports

Use reversed priority, zero shift, route and command, thresholds 113 and 118. After first clearance fund 10 with 66. Start each signed count after that clearance. After 10[114] give 36 further units there. In E give the last unit in that same admission. In L wait for clearance before giving it. Thus the two recorded programs are 37 then zero and 36 then one. Both end at clearance.

| Observer and entries | E, early | L, late |
|---|---|---|
| 8[54–55] | +3, −3 | −3, +3 |
| 3[111–113] | +10, −8, +8 | +8, −8, +10 |
| 10[179–180] | −42, +23 | +23, −42 |

A plus sign is a receipt. These six changed entries exhaust the differences across eight complete books. At 8 the first 53 agree. The 19th receipt from 3 and the ninth issue to 3 exchange order. Both entries are already present before the last grant in L. At 38 the [work estimate](pulses/METER.md) uses six receipts from 21 and 21 from 23, giving 100 in each case against 103 new units admitted. The estimate is within its error bound. Even the exact admitted totals fail to distinguish the two programs.

Match the payments on each directed contact by ordinal. In E follow 8[54] through 8[55] to 3[113]. In L follow 8[54] directly to 3[111]. Both paths go through 3[114] to 10[182]. At this last receipt from 3, observer 10 can read its own entry 179. This is a local test. The matched paths do not say that 10 received a transcript of 8's book. When comparing later, predict all three rows from any one of them on this pair. The sign at 8 and the identity at 3 give two places to check the prediction on the same trial.

## Does the law admit the same last unit?

Yes for the signed comparison, with a distinction in the funding record. Replace the batch of 37 in E by 36 and then one **at the same cut**, with no service between. Call this trial E′. This is a deduction from the recorded run.

In [advance_reserved](../../continuation.py) admitting a positive batch adds its size to stock, subtracts the same amount from the reservation, appends its size to the funding log at the current local version and resets the quiet counter. With limit zero the [service loop](../../service.c) performs no half-visit. Consequently E and E′ resume with identical inputs to every native payment operation. The [fields supplied to the service](../../engine.py) omit the funding log. Induction gives identical signed records for E and E′, including all three reports. This holds for the specified continuation with no later control reading the funding marks.

Observer 10 can still tell E from E′ on asking for the batch sizes. It reads [37] versus [36, 1] at that cut. **Use E′ and L for the common operation test.** They really do have the same admission of 36 and the same remaining reservation at the decision. On either input the one-unit call appends one at the then current local version. On identical inputs the update gives identical outputs, including that mark. Calling it at a later version can give a different mark. There is no identification of the two completed journals.

This proves the split for the reports and identifies a common admission rule on the registered inputs. It does not bound how a physical controller acts on other inputs, whether its timing leaks to a detector or whether the intervening motion is autonomous. Below E denotes the early trial with this split.

## One test after both grants

Use the **same** binary test at 10 on both arms, for example whether entry 179 paid 42, sampled after entry 182 and before the issue at entry 183. Let $p_E,p_L$ be its yes probabilities. Set
$$
 b=\sqrt{p_E p_L}+\sqrt{(1-p_E)(1-p_L)}.
$$
The deterministic books give opposite answers. Applying $b=0$ to a physical account requires those certain predictions on the specified preparation, or a corresponding proof. With errors, use an upper confidence bound on b. A single observed pair cannot justify certainty in a statistical experiment.

For the following implication assume:

* A common preparation just after the 36 units and before any other action. An immediate additional unit and a later unit implement the same quantum channel C. Use the split early preparation above. C may change the energy and carry a receipt. It cannot read an external trial label. Test the split batch and the operation on independent inputs at both dates.
* In E the preparation passes through C and then evolves freely to the test. In L it evolves freely, passes through C and evolves freely again. Free segments are autonomous unitary evolutions on the covered apparatus, including its controls, memory and any environment used for the records. The generators can differ between segments. Keep all record-dependent control internal. Require a common test on the output space, with any necessary frame changes calibrated. No other arm-dependent operation or signal is allowed.
* Within each arm use fixed elapsed intervals on matched copies, with the test at the indicated cut. Check that those times reach the cut without selection on the answer. Timing by the controller and stopping decisions must be accounted for. One can instead prove the bound on every matched preparation with its own fixed intervals and the same uniform bounds. The clocks of E and L need not agree.

These are testable conditions for the effective description. The native batches alone establish neither the physical channel nor the free evolution.

### Cost of the distinction

For a segment of duration t and mean excitation e above the ground in conjugate units, define
$$
 x=0.735\,et/\hbar,\qquad f(x)=\arccos(1-x)\quad(0\le x\le1).
$$
For $x\le1$ the angle between a purified input and its evolved vector, with the ground phase removed, is at most $f(x)$. Indeed the real part of the overlap is at least $1-x$ by the [cosine bound](SOURCE_WINDOWS.md#a-stronger-numerical-bound) applied to each energy. Use the ordinary angle of complex vectors with real inner product. No stationarity of the input is required.

Purify the common preparation and use the same isometric dilation V of C in both arms. Keep discarded registers inert. With S for free evolution in E and P, Q in order in L, compare
$$
 SV\psi,\quad V\psi,\quad VP\psi,\quad QVP\psi.
$$
Each step uses just one segment. The middle step preserves the angle by isometry. For the two endpoints the modulus of the overlap is at most b, by inserting the two positive effects summing to the identity and using Cauchy–Schwarz. Thus the three angles sum to at least $\arccos b$. This also follows by writing a channel with operators $C_j$ as $V\psi=\sum_j C_j\psi\otimes|j\rangle$.

Write $A_i=\sum et/\hbar$ over the segments of arm i. If both $0.735 A_i\le x\le1$, concavity of f on this interval gives
$$
 \arccos b\le f(x)+2f(x/2).
$$
At $x=1/5$ the cosine of the right side is $(4/5)(31/50)-(3/5)(9/50)\sqrt{19}>1/40$, with the sum below $\pi$. Consequently
$$
 b\le 1/40 \quad\Longrightarrow\quad
 \max(A_E,A_L)>\frac{1}{5\cdot0.735}.
$$
For instance both error probabilities at most $1/6400$ suffice. For a noisier instrument use the inequality with a smaller x. This argument needs no lower bound on the absolute energy before the grant. It charges the evolution on both sides of the intervention to the respective source.

### How much can the controller give away?

The same comparison admits a direct control for imperfect matching. The two controller branches can implement channels $C_E$ and $C_L$. Use the same initial preparation, including the incoming memory and every side input, and compare the two channels **on this preparation**. Bound the probability difference by $\delta$ for every effect on the retained output. Equivalently bound its trace distance. Changing a dummy launch label and finding one large difference can refute the calibration. Agreement of one detector cannot certify it.

To see the correction, use the angle $\theta(p)=\arccos\sqrt p$ of a yes probability. The distance between two such angles is the arccosine of the two-outcome overlap. Apply the same final effect to the following five outputs, writing $\rho$ for the common input and S, P, Q for conjugation by the three free evolutions.
$$
 SC_E\rho,\quad C_E\rho,\quad C_L\rho,\quad C_L P\rho,
 \quad Q C_L P\rho.
$$
The first, third and fourth comparisons have the previous bounds by the same purification argument. The added comparison costs at most $\arcsin\sqrt\delta$ since $|p-q|\ge\sin^2(\theta(p)-\theta(q))$. No hypothetical swapped trajectory needs a bound on its energy.

For example $b\le1/10$ and $\delta\le1/9$ still force one $0.735 A_i>1/10$. Indeed $\cos(f(1/10)+2f(1/20))>0.45$ and adding $\arcsin(1/3)$ leaves the cosine above 0.1. The angles are within $[0,\pi]$. This weaker test tolerates yes and no error probabilities up to $1/400$ each.

## A prediction for two releases

Use [the stationary exterior, mass and pilot hypotheses](../phase_marks/FALL.md#the-physical-premises) separately in each arm. In particular take light speed one, no shortcuts, tangent launch from 19, calibrated spacing ratio at least one and arrival sine at 40 at most one half. Require the same exterior within an arm through all clearances and grants. Let $T_i$ be 40's time between receipts 1 and 22 and $D_i$ the radial crossing time. Convert all segment durations and conjugate energies into 40's stationary units in that arm. Let $Z_i=M_i/F_{40,i}$ be the mass length divided by the lapse. Establish $Z_i\ge\eta_i G_{\rm N} e$ for **each** free segment in that arm with independent $\eta_i>0$. Include all drivers. The [release inequality](../phase_marks/FALL.md#predict-the-release-without-using-it-in-the-fit) gives $g_i D_i^2\ge2Z_i/3$ for the local inward acceleration of a released probe at 19.

Use five disjoint intervals on 40, with endpoints 1, 4, 7, 10, 13 and 22. Through 23 they enclose the following entries of 10 in both programs.

| Receipts at 40 | 1–4 | 4–7 | 7–10 | 10–13 | 13–22 |
|---|---|---|---|---|---|
| Entries at 10 | 7–28 | 33–55 | 60–82 | 91–105 | 111–183 |

The last interval contains the entire comparison. In L the clearance after entry 180 precedes the last grant and entry 181. Do not count crossings internal to that last interval a second time. Thus $\sum t\le T_i-10D_i$, even dropping the time used to admit the units. It follows that
$$
 A_i\le\frac{3g_i D_i^2(T_i-10D_i)}{2\eta_i G_{\rm N}\hbar}
 \le\frac{g_i T_i^3}{450\eta_i G_{\rm N}\hbar},
$$
where the maximum occurs at $D_i=T_i/15$. Hence
$$
 \boxed{b\le1/40\quad\Longrightarrow\quad
 \max_{i=E,L}\frac{g_i T_i^3}{\eta_i G_{\rm N}\hbar}>122.}
$$
Under the relaxed test with $b\le1/10$ and $\delta\le1/9$, replace 122 by **61**. This predicts that **at least one** release clears the stated bound. It does not predict which, a difference of accelerations or any equality of the two elapsed times. Neither release can be used in fitting the source coverage or the pilot.

**Controls.** A supplied arm tag could set the detector directly at zero free energy. A common channel with no intervening evolution returns identical probabilities. A detector using only 40's signed book or the totals at 38 also misses the distinction. Check the common channel, a fixed final detector and the coverage on these exact programs before applying the bound. A different serial or paired funding schedule, even at this opening, needs its own records and optical tests.

Run `python3 -IBS source_windows.py` here. The replay checks the preparation, tickets, signs, enclosures, work counts and rational inequalities. The quantum and gravitational implications are analytic and conditional.
