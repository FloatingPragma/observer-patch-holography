# How accurately must the four phases agree?

This is a finite test of the [two path clocks](BRANCHES.md), level-indexed repair v0.1. The final law remains open. Over a bounded range, rational frequencies can exclude wrong intervals. Using all four measured lines considerably increases the cost of a false reading if the lines refer to the same elapsed interval.

## 2a · Measured phases and extra premises

With the two branches active, 527 reads two cyclic advances per appointment. Observers 520 and 524 read two others. In cycles, the frequencies are respectively
\[
 (7/48,16/107),\qquad (55/144,41/107).
\]
The books establish rotations at integer appointments. For a test with arbitrary real durations, suppose these are continuous harmonics at the displayed frequencies in one calibrated unit. Suppose all four comparisons sample a **common** distribution of elapsed intervals. This requires the event correspondence and the cancellation of differential delays. The harmonic interpolation, unit, common distribution and time bound below are premises.

Let \(x\) be the actual interval minus the proposed one in these units. The sum of the mean phase defects is
\[
 D=\mathbb E\sum_f(1-\cos(2\pi f x)).
\]
It uses the real part of each mean complex phase after removal of the proposed rotation. The four variances need not be independent.

## 2b · From phase error to time error

For any of the lists in the table set \(Q(x)=\sum_f\mathrm{dist}(fx,\mathbb Z)^2\). The chord bound for sine gives \(D\ge8\,\mathbb E Q(x)\). Write \(q_*\) for the minimum of \(Q\) on \(1/2\le |x|\le500\).

| Observers | Common continuous period | \(q_*\) | Positive minimizing offset, approximately |
| --- | ---: | ---: | ---: |
| 527 | 5,136 | \(64/1150825\) | 267.465 |
| 520 and 524 | 15,408 | \(361/69490441\) | 2.614 |
| All three | 15,408 | \(373932/39923933\) | 33.965 |

To compute the minima, use symmetry and cut the positive interval wherever a line reaches a half-integer. On each piece the nearest integers \(k_f\) are fixed in the interior. Clip \(\sum f k_f/\sum f^2\) to the piece and evaluate the sum of squares there. The [calculation](sensitivity.py) uses fractions throughout. Common periods follow by writing the frequencies over a common denominator and dividing by the greatest common divisor of the numerators.

Assuming \(|x|\le500\) almost surely, all four lines together imply
\[
 \Pr(|x|\ge1/2)\le\min(1,D/(8q_*)),\qquad 8q_*>0.07492.
\]
At zero defect this fixes the real interval exactly. In fact for \(|x|<1/2\) every nearest integer is zero, so \(Q(x)=x^2\sum f^2\). The bound is an implication for a measured defect, without a claim about the precision of physical phase measurements. The [two-frequency theorem](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) treats an irrational ratio and zero defect on unbounded support.

### Why the interpolation matters

Add arbitrary integer turns per appointment to the four frequencies. All sampled data remain identical. For a concrete control put the four rates over 15,408, whose prime factors exclude five. Change each numerator by a multiple of 15,408 to make it divisible by five. Then \(15408/5\) is a common period. More generally, replacing five by 101 makes the common return \(15408/101<153\), inside the tested range. A wrong **real** interval can therefore give zero defect on these alternatives. Integer offsets have unchanged predictions for all lifts.

The finite readings exclude the wrong integer appointments within the test window. Removing the real-time alternatives requires an independent comparison between appointments or physical bounds on the generators. Taking a limit of the rates does not select a finite interpolation.

Run `python -IBS sensitivity.py` here for the exact extrema.
