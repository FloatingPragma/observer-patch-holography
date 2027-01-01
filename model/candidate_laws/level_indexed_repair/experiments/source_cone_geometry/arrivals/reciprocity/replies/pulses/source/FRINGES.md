# Can two clock readings agree on the wrong interval?

**Yes.** On the same path a source change shifts both measured phases together. Two other paths catch 152 of 160 such comparisons. In the remaining eight even the four whole binary records coincide with those of a changed appointment. A clock can be precise and still give a false time when a source affects the apparatus.

These are readings on the [two-unit records](README.md) of level-indexed repair v0.1. The final law remains open. [Test design](FRINGE_PLAN.md) · [Reader](fringes.py) · [Terminal period proof](../TERMINAL.md)

## 2a · Two lines that observers can actually read

At 284 use each intake containing a payment from 287. Record a one if 275 did not also pay. At 527 use 522 as the reference and 524 as the tested payer. Follow matched tickets along the second [route](PLAN.md) starting at 282. This comparison uses each receiver's own sequence. The two signals come from adjacent sites on one path. They share the drive.

On all 168 openings, over the first 144 intakes in the comparison, the largest nonconstant Fourier components have **55 and 21 cycles** respectively. We select the largest magnitude among the 72 positive bins through the Nyquist frequency at each detector. Both counts also equal the number of omissions. The equality of those two ways of finding the frequency needs a check. On the same cyclic table, 514 misses eight payments from 537 but its strongest component is at 55.

An interval of j reference appointments moves a length-144 window forward by j. For a periodic word the complex coefficient at bin f then changes by the factor \(\exp(2\pi i f j/144)\) with the reader's sign convention. Take just the two measured phase differences. The pair identifies j modulo 144. In fact 55 alone is invertible modulo 144, so 21 supplies a check. The phases at 527 from 520 and at 282 from 277 should advance by j eighths and j thirds of a cycle.

All **24,192** gaps from 0 through 143 are recovered, including the two other predictions. All 168 gaps of 144 repeat. These are overlapping comparisons on supplied clocks, with the appointment numbers reserved for forming and scoring the windows.

## 1 · Why the first line is always present

Let the supplied path have length \(d\ge2\), with site 1 next to the collector. Set \(Q_{-1}=0,\ Q_0=1,\ Q_j=3Q_{j-1}-Q_{j-2}\), \(q=Q_d\) and \(h=Q_{d-1}\). The [period argument](../TERMINAL.md) gives \(Q_{d-i}\) omissions per door of site i per q turns after the transient. At **any one door of the first site** the omission bit has the stronger form

\[
 b_t=\left\lfloor\frac{(t+1)h+a}{q}\right\rfloor-
      \left\lfloor\frac{th+a}{q}\right\rfloor .
\]

Thus over any N consecutive turns the omission count is within one of \(Nh/q\). The unknown intercept a is a position on the clock.

1. At one lane consider the next h visits of its sites. At site i subtract \(B_i=Q_{d-i-1}\) from the omissions on each door. The three differences have one weak sign because omissions use the doors in reverse cyclic order. Their sum has the same sign as each nonzero difference.
2. On the next lane each site's sum is the sum of the differences sent by its neighbours, **plus one at site d**. Indeed \(B_0=h\) accounts for the absent input from collection, and \(B_{d-1}=1,\ B_d=0\). Other external working inputs have no losses. Reserves have drained.
3. In path order drop zeros, append a positive sign at the right and compress equal runs. Each next list is a subsequence of its predecessor. Use the appended sign for the last positive run. For each earlier run choose a site with that sign and a transmitting neighbour of the same sign. The only possible positive sign created by the extra one at d belongs to the last run. Successive selected sites are separated by at least two positions, so their transmitting neighbours occur in order and cannot coincide. Periodicity forces the list to be constant.
4. The recurrence gives \(h^2=qQ_{d-2}+1\) by induction. At the first site each door's differences therefore sum to one over the q starting positions. Its site sum must sometimes be positive. The constant sign list must start positive. So this site's differences can never be negative. Each door has exactly one h-window with one more omission than \(Q_{d-2}\).
5. For a chosen door subtract consecutive window totals. The differences \(b_{t+h}-b_t\) are zero except at two places, one rise and one fall. Stepping by h visits the entire cycle, since \(h^2\equiv1\bmod q\). The ones occupy a single interval of length h in this order. In the coordinate \(th\bmod q\) each such step advances by one. Moving the interval to the last h residues by adding a gives the formula.

At bin \(f\ne0\) the magnitude is therefore
\[
  \frac{|\sin(\pi kh/q)|}{|\sin(\pi k/q)|},
  \qquad k=fh\bmod q .
\]
This is the sum of h consecutive complex powers. The maximum is at \(k=\pm1\), hence \(f=\pm h\). Indeed for other k the magnitude is at most \(1/\sin(2\pi/q)\). The value at one is larger since \(q\ge8\) and \(1/3\le h/q<1/2\). The second site needs its own measurement. Its length-144 word fails the floor formula on every tested opening.

## 2b · Quantitative limits of the phase test

The ratio of the first two omission **rates** is \(Q_{d-1}/Q_{d-2}\), which tends to \((3+\sqrt5)/2\) by the recurrence. The finite value here is 55/21. The [clock theorem](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) assumes an irrational ratio and zero expected phase losses for a common elapsed time. The measured finite frequencies are rational. The limit of the rate ratios alone establishes neither the two physical frequencies nor their common time.

For a proposed common integer gap j relative to its target take the sum of \(1-\cos(2\pi f j/144)\) over the measured bins. Enumerating all nonzero residues gives the following minima.

| Bins | Least sum | Residues attaining it |
|---|---:|---|
| 55, 21 | 0.009506917 | 55, 89 |
| 55, 21, 18, 48 | 0.986330254 | 63, 81 |

Under a common distribution of integer gaps the probability of a wrong residue is at most the expected sum divided by the exact minimum. This follows by bounding the sum below on every wrong residue. A distribution on the target and a minimizing residue attains the bound up to probability one. Multiples of 144 are invisible. Neither continuous offsets nor systematic changes to the instruments are covered.

For the source control keep the appointment fixed. Against the matching blank, every additional purchase of weight W makes both lines read a shift of \(-W\bmod144\). The unrelated references see zero. Only the purchase at 524 and 542 passes all four tests, with W equal to 24. Even the full omission words agree with the blank shifted by 120 places. Comparing those preparations tests the interpretation of a reading. The shifted phase supplies no independent duration.

Run `python -IBS fringes.py` here to check the records and the minima.
