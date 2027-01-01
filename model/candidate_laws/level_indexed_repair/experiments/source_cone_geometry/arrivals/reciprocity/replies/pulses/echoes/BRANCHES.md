# Two clock comparisons from three receivers

**527 recovers each of 500 later intervals. So do 520 and 524 together, reading different payments.** Both results hold at either priority. Supplying two more neighbours leaves both clocks periodic and causes the two decoders to return 453 and 357 wrong intervals respectively. This is a result on complete Level 3 settlements of level-indexed repair v0.1. The final law remains open.

The interval unit is a matched group of payments. The records have yet to calibrate it as proper time. The [receipt clock](CREDITS.md) on another preparation also repeats. Here we test a way to increase the time over which different frequencies can distinguish durations, and derive what happens to the rates in a family of longer instruments.

## 1 · Two choices of supply

Keep the [registered opening](BRANCH_PLAN.md), contacts, number of units and service rule. From collection the two paths run through

* 273, 520, 609, 560, 567 on the left,
* 275, 524, 537, 542, 541 on the right.

On the right, 514 connects to 537 and 516 connects to 541. Each has two other working neighbours. In the control 514 and 516 have enough reserve to pay at every opportunity. In the changed preparation both start with just their resident. Moving their reserves to 0 leaves the two sites driven by what they receive. This adds two active branches without changing any contact.

Give the remaining outside working neighbours of the devices, including 527, and also 522, a reserve of 3,000 each. This buys at least 1,000 full turns even with no incoming help. Both clocks share this preparation. There are no later admissions. The [acquisition](branch_settle.py) checks the contact assumptions and runs each complete sphere to settlement twice.

## 2a · What the receivers read

At 527 take a triple of issues, one through each door. Its preceding incoming block includes 522. Record whether 520 and 524 were absent. Independently, 520 and 524 match the corresponding payments from 527 by contact, ordinal and payload. In their respective intake blocks they ask whether 273 and 275 were absent. Each intake ends before the next, since a payment from 527 funds an issue. The [reader](branches.py) checks the entries through 990 triples. This comparison aligns events. It does not assign simultaneous dates to remote receipts.

Take one window ending at triple 440. The predicted frequencies are the fractions of omissions derived below. In each window compute the complex sum of the omission bits \(b_j\) with weights \(\exp(-2\pi i f j)\). A cyclic shift forward by one appointment multiplies the sum by \(\exp(2\pi i f)\). A zero coefficient would defeat the clock. The smallest measured magnitude over the four lines and both preparations at either priority is above 16 before normalization.

| Device | At 527 from 520 | At 527 from 524 | At 520 from 273 | At 524 from 275 |
| --- | ---: | ---: | ---: | ---: |
| Two straight paths | 21/144 | 21/144 | 55/144 | 55/144 |
| Two active branches | 21/144 | 48/321 | 55/144 | 123/321 |

The unreduced denominators are the registered window lengths. Every predicted next bit for 500 further appointments agreed on all four lines in all four settlements. This checks 8,000 individual bits, many from overlapping windows. It checks periodicity on those windows only.

The [single comparison](CUT.md) uses the internal issue doors and outward payments to recover a phase even without a Fourier window. Its signal survives in the ideal family under the stated supply conditions.

## 2b · Withhold the interval

Given the quotient of the new coefficient by the reference coefficient, find the displacement modulo the reduced denominator. The two residues select one displacement modulo the least common multiple. Give the decoder neither the appointment number nor an external clock. Score the smallest nonnegative answer against intervals 1 through 500.

| Reader | First repeated phase pair, active branches | Wrong intervals | First repeat, control | Wrong intervals |
| --- | ---: | ---: | ---: | ---: |
| 527 | 5,136 | 0 | 48 | 453 |
| 520 and 524 together | 15,408 | 0 | 144 | 357 |

These figures hold separately at each priority. The periods follow from the rotations. No run watched 15,408 appointments. Even in the control all four binary forecasts pass. The periods limit how long the records can date an event without a lap count. Different cyclic phases help, while two copies of the same frequency give no extension. The two readers share the matching tickets and the drive.

### Why these particular rates follow from the repair

On either finite device let \(A\) be its internal adjacency and \(B=3I-A\). For a selected measured exit at site \(j\), solve \(Bx=e_j\). Here \(j=2\) for the clocks at 527 and \(j=1\) for their correspondents. Give that exit value one and all other exterior doors value zero. Thus each \(x_i\) averages its three neighbours' values including exterior values. Every site connects to the exterior, so the maximum principle gives a unique solution with \(0\le x_i\le1\).

Count each spendable unit at \(i\) with weight \(x_i\). Also attach a correction to its ready door. On advancing across a door with destination value \(y\) the correction changes by \(x_i-y\). This is well defined since three advances sum to zero. A payment inside preserves the total \(H\), an exterior receipt adds \(x_i\), and an exit subtracts its exterior value. This is a calculation on the law extending the [path argument](../README.md). No receiver reads hidden holdings.

The sum of \(x_i\) over exterior input doors, counted with multiplicity, is one by summing \(Bx=e_j\). Only the collector at the first site fails to pay. For \(N\) whole turns under full supply and \(M_j\) omissions on the selected exit,
\[
 H_{\rm end}-H_{\rm start}=N(1-x_1)-(N-M_j)=M_j-Nx_1 .
\]
This comparison uses cuts at the same lane boundary. On the right and left paths every internal site starts with one resident. Before another visit it receives at most three units, hence at most three are spendable. The oscillation of its correction is at most \(3x_i\), by summing positive advances. Sites of internal degree below three have total weight at most one. The degree-three sites are mutually nonadjacent, have no selected exit, and each other site neighbours at most two of them. Summing their averaging equations bounds their total weight by \(2/3\). Consequently
\[
 |M_j-Nx_1|\le6\sum_i x_i\le10
\]
independently of path length. This proves an omission rate, without assuming that a finite observation has reached a periodic orbit. The observations separately check the phase lines and the exact counts.

Write \(p=B^{-1}e_1\). By symmetry \(x_1=p_j\). Eliminate each added leaf using \(p_{\rm leaf}=p_i/3\). For a path ending at \(d\), set \(p_0=1,p_{d+1}=0\). Then
\[
 a_i p_i=p_{i-1}+p_{i+1},\qquad
 a_i=3\ \text{except at a branch attachment, where } a_i=8/3.
\]
Back substitution gives the four rates in the table. The calculation does not fit the measured frequencies.

### What changes in a longer family?

Keep an additional leaf at every odd site from three onwards on the right. Continue the plain path on the left. This is an analytical family with the stated external supply. Only length five was mounted here.

Starting from zero at the far end, the ratios \(p_i/p_{i-1}\) follow \(z\mapsto1/(a_i-z)\) backwards. Both maps preserve \([0,1/2]\) and have derivatives below \(1/4\) there. This gives geometric convergence with length. On the left the limiting first ratio is \((3-\sqrt5)/2\). On the right the limiting second ratio solves \(z=1/(3-1/(8/3-z))\), giving \(z=(4-2\sqrt2)/3\). Thus the limiting two rates at 527 are
\[
 f_L=(7-3\sqrt5)/2,\qquad
 f_R=z/(3-z)=(28-18\sqrt2)/17.
\]
The two first-site rates are \((1+f_L)/3,(1+f_R)/3\). In either pair, one and the two limits are rationally independent. For instance, a rational relation would express one square root as a rational combination of one and the other square root. Squaring excludes this by irrationality of \(\sqrt2,\sqrt5,\sqrt{10}\).

**Why this matters for time.** A frequency sampled at integer appointments can change by any integer without changing the samples. For any two fixed integer changes the limiting ratio remains irrational. In contrast, on a single path the second rate equals three times the first minus one. Adding one to the second makes the ratio three. This removes one ambiguity in the choice of instruments. The proof concerns limits of rates. It does not show convergence of the observed Fourier amplitudes, a continuous oscillation, or independent clocks on an unbounded sphere.

The [finite sensitivity test](SENSITIVITY.md) quantifies the information in the four lines without using that limit.

## Replay

Placement one, seed 61081, 51,000 units. The [three books per settlement](branches.json.gz) have archive SHA-256 `814633c83718e51dbdbaf72cb0770fa96e14412f39a9ebd7bb71d0f2481384c3`. Each record includes the complete settlement fingerprint. Run `python -IB branch_settle.py` with the native dependencies to reproduce all four openings and verify the saved entries. Run `python -IBS branches.py` to check the forecasts and recover the intervals.
