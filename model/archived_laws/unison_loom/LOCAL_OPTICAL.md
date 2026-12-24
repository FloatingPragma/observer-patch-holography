# Can each corner have its own clock calibration?

**Yes. Even with a different starting interaction weight
at every corner, the direct modular conversion predicts
too little late electric response on each of the four
320-home spheres.** A slower expansion and a steady scale
both survive. This comparison keeps the calibrated electric
detectors. It allows unknown local weights for the kick
and never evolves a link past preparation.

[Plan](LOCAL_OPTICAL_PLAN.md) · [Reader](local_optical.py)
· [All 90 comparisons](local_optical.json)
· [Independent checks](test_local_optical.py)
· [Finite inequalities](LocalOptical.lean)

## 2b · What would an expanding observer predict?

Give each active period the same proper duration T.
In the expanding flat chart of the [paired-clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010),
a fixed comoving optical standard gives successive intervals
in ratio \(\exp(-HT)\). An arbitrary starting date or
constant local scale changes the first interval. If the
first [hand calibration](MODULAR_CLOCK.md) on L1 also
gives the limiting current's modular parameter in the
same units, the expanding branch with no extra turns gives
\[
 HT=2\pi\theta/\log 3=3.00455,\qquad
 \theta=0.5253441\ {\rm radians}.
\]
This requires identification of the hand's increments
through resets, their proper duration and the optical
standard. Test this correspondence by letting the
effective electric kick coefficient b at each corner
f obey only
\[
             0\le b_{if}\le b_{0f}\exp(-g i).
\]
Index i counts active writes from zero at each origin.
A constant local multiplier of the optical interval
implies this inequality at \(g=HT\). Faster local
decay is allowed. The initial weights may differ even
between settlements. A [previous comparison](PHASE_STEP.md)
required a common starting weight. This test gives up
precision to remove that assumption.

## 1 · Bound the first kick from paths of one or two edges

Use the [eight matching deliveries](LOCAL_RATE.md#1--what-was-actually-delivered)
to 0 and 79 or 319. Condition on first pulse differences
and the repair ledger. The [electric balance](BALANCE.md)
uses signed ring incidence C, \(B=C\,\mathrm{diag}(6/\deg)\),
recorded transfer J and noiseless force
\(z=(2\Im\operatorname{tr}_3 W-3\Im\operatorname{tr}_2 W)/5\).
With initial central electricity zero the mean of the
first closing c is \(J_0-B(b_0 z_0)\), with products
inside parentheses taken pointwise. The first opening
differences and port responses determine \(z_0\) by the
initial ordered loop product. This is a calibration. No
late loop or electric observation estimates that force.

Orient the rings coherently using signs s with \(Cs=0\).
For each f choose a shortest path to a corner k with
opposite sign of \(s_k z_{0k}\) to \(s_f z_{0f}\).
Choose ties by seam order. Multiply the path by the
starting sign. The resulting signed vector p satisfies
\[
 p^\top C = \operatorname{sign}(z_{0f})e_f^\top+
             \operatorname{sign}(z_{0k})e_k^\top .
\]
Thus the expectation of \(p^\top(J_0-c_0)\) is a sum
of two nonnegative terms. It bounds each separately.
For a path of length d the standard deviation is
\(\sqrt{3d}\). With \(u=\Phi^{-1}(1-0.01/816)\),
form the simultaneous upper bounds
\[
 K_f=\frac{\max(0,p^\top(J_0-c_0)+u\sqrt{3d})}
                 {(6/\deg f)|z_{0f}|}.
\]
A union bound allows the paths to overlap.

All 816 starting forces exclude zero at 224-bit ball
precision. The smallest absolute value exceeds 0.000201.
Of the paths, 804 have one edge and 12 have two.
The [calculation](local_optical.py) uses a lower magnitude
for each first force and adds \(10^{-10}\) in the
numerator. The remaining statistics use floating point.
An independent [matrix calculation](test_local_optical.py)
checks initial traces, gradients and shortest paths.
Without the opposite signs the unknown common potential
can escape this bound. The same-sign control stops there.

## 2a · Let every later loop take any allowed value

Take a late window of closings and the following
opening averages o. Subtract the cumulative recorded
transfers from both. For each seam centre the closing
series by its window average to give weights w. Let
\(Y_i=o_{i+1}-\sum_{j\le i}J_j\) and define
\[
 Z=\frac{\sum_i w_i^\top Y_i}{\sqrt3\|w\|},\qquad
 R_i=\sum_{j\ge i}w_j .
\]
Take the Euclidean norm over all components. Under the
independent Gaussian meters, conditional on the ledger,
first settings and closings, Z has variance one for
nonzero w. This needs opening averages independent of
the differences used for repair. All pulse and coefficient
choices must be independent of the scoring errors under
this conditioning. A zero filter gives no comparison.

A constant electric offset on a seam cancels. In
particular the earlier accumulated force cancels.
Moving the running sum to the filter gives the
conditional numerator mean
\(-\sum_i R_i^\top B(b_i z_i)\).
Since the two unitary traces have magnitudes at
most three and two, \(|z_{if}|\le12/5\) for every
later response. Whenever the starting bounds hold,
\[
 |\mathbb E Z|\ \le\
 A(g)=\frac{12}{5\sqrt3\|w\|}
      \sum_i e^{-g i}\sum_f K_f |(R_i^\top B)_f|.
\]
This uses no assumptions about the later turn sequence
beyond the stated balance and trace bound. The [Lean
proof](LocalOptical.lean) checks the initial inequality,
movement of the finite sum, envelope and exclusion
implications. The detector probabilities, preparation
and numerical results are separate.

Use the last half, quarter or eighth of all possible pairs,
rounding down. Keep all seams, both endpoints in the better
half of corner bounds, or the three contacts at home 0.
Use each settlement and both pooled levels separately.
Pool by concatenating the filters before normalization.
The one-sided threshold for \(Z-A(g)\) is
\(\Phi^{-1}(1-0.04/90)=3.32352\).
The initial and late allowances sum to 0.05 within this
family. Every term of A is nonnegative and decreases
or stays constant with g. A single noise event per panel
therefore covers all g. This is a retrospective use of
the archive. The allowance does not cover all prior
investigations.

### What did the two receivers find?

| Last half, all seams | Opening averages | Z | A at direct modular rate | Excluded g from |
| --- | ---: | ---: | ---: | ---: |
| L2-6093 | 39360 | 19.53 | 5.86 × 10⁻¹⁰⁷ | 0.07082 |
| L2-7093 | 20640 | 11.84 | 5.00 × 10⁻⁵⁵ | 0.18314 |
| L2-8093 | 15360 | 12.13 | 1.08 × 10⁻⁴² | 0.17516 |
| L2-9093 | 10080 | 9.61 | 6.17 × 10⁻²⁸ | 0.30455 |
| Pooled L2 | 85440 | 27.53 | 2.10 × 10⁻²⁸ | 0.21963 |
| Pooled L1 | 3120 | 4.71 | 0.000474 | 1.11417 |

Round exclusions upwards. For the common hypothesis the
strongest covered comparison is L2-6093, last quarter,
both incident corners in the better half. It excludes
\(g\ge0.04675\). None excludes zero or
\(g=\log(11/9)/13\). A reversed filter has maximum
score below 1.71 at the direct rate. A constant residual
control gives a zero filter. The poor bounds from small
initial forces explain why pooling can weaken an exclusion.

### How much could observer 0 check during repair?

Use the first copy of each initial seam comparison
available at 0. They are all there by **local version
23** on each L2 history. Next erase all other homes'
payloads after their first write. On contacts 4, 244
and 1 use only home 0's own later closings, openings
and load tuples. The [independent test](test_local_optical.py)
rebuilds the initial bounds from the commitment bytes
and uses a matrix for the running sum. It reproduces
the following comparison.

| History | Local closing versions | Following openings | Z |
| --- | ---: | ---: | ---: |
| L2-6093 | 83–164 | 246 | 3.32513 |
| L2-7093 | 44–86 | 129 | 2.72567 |
| L2-8093 | 34–65 | 96 | 1.68681 |
| L2-9093 | 23–43 | 63 | 1.05297 |

Only the first passes the cutoff, by 0.00161. This
small margin depends on the detector model. The window
is defined using the eventual last active write. The
observer can tabulate all possible windows and choose the
one ending at settlement. No observer has the pooled
sample during one history.

## 2b · What freedom remains in a spacetime reading?

Suppose the optical intervals actually shrink at
the direct modular rate. Write the kick as
\(b_{if}=m_{if} h_{0f}\exp(-3.0045489\ldots\,i)\).
A multiplier m constant in time at each place fails
the comparison. Even allowing a common upper bound M
on all ratios \(m_{if}/m_{0f}\) multiplies A by at most M.
The L2-6093 last-quarter comparison on 130 seams has
\(Z=6.25848\) against \(A=3.1261\times10^{-161}\).
It would require M above \(9\times10^{160}\) to escape
this particular exclusion. This statement assumes fixed
positive initial multipliers and the tested optical units.

A changing ruler is a separate possibility. A fixed
proper rod would shrink in comoving units as the same
exponential. The optical interval divided by that length
would stay constant. This observation about units supplies
no rod or comoving reference in the records. The [three
compatible clock placements](IMPULSE_CLOCK.md) remain.
To test the expansion of a region around the observer
one needs a comparison tied to the same targets, for
example [two returns](GAP_CLOCK.md) with calibrated
turnaround and a verified light path. A growing list
of visible origins supplies a survey depth only.
