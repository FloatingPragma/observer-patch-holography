# Can one comparison see the earlier current and the clock?

The first [clock comparison](CLOCK_PLAN.md) cannot resolve the
first impulse on the crossing links. Both are zero. A feasibility
check, repeated once from initialization, found that the new
opening below preserves the two paths and all peer lists. It
changed a prior sign at 8. Those six pilot settlements supply
no scores. Keep the law unchanged.

## 1 · Source, path and choice

On the selected preparation set the initial loads at 2 and 3 to
$1-q$ and $1+q$, $q=-1,0,1$. For +1 add a full turn to 3's
offer contrast with 4 so the extra unit stays until meeting 2.
At all three settings subtract one standard unit from the first
closing error at 2–3. This supplied timing control keeps that
meeting early on write two. Exclude this biased meter from the
work measurement. The first gain at 2–3 should be q, the second
+1. Only this first gain should differ across preparations.
Check this on all settings, including both endpoints and the
six-to-twelve and fifteen-to-three journeys. An early stop
or loss of either read fails the comparison.

Use 384 trials per q. Refresh the common part of the two
second opening errors at 2–3 with independent variance 3 in
meter units, preserving their measured difference. Refresh the
second closing errors and hand draws after write one. Use
NumPy streams [202612612,q+1,index,0 or 1] for meter and
detector errors. Include all signs. Each trial starts at the
opening, runs through actual consent, reverses service and
checks all twenty deliveries.

## 2a · A work prediction with no fitted charge

For the second unit crossing, use the mean m of the two opening
meters at 2–3. The source-first work is $m/6+1/12$ in expectation.
The half difference of the means of the work on + and −
is predicted to be 1/6 with standard error $\sqrt{3/(2N)}/6$.
Keep the full 3-error band. The neutral arm checks the intercept.
The action unit and field normalization are the previous ones.

## 2b · Two readings of the same signs

Use the earlier Relay calibration once. At 12 measure the
transported triplet column. At 3 separate the normalized
triplet contributions u and v of the axial and rotating clock
branches. Include the nominal last turn in v. For the triplet
column $T=\sqrt{1-w}u+\sqrt w v$, take $h=(u+iv)/\sqrt2$
up to a phase chosen so $h^\dagger T=1/\sqrt2$. Use the fixed
plus ray $(h+iD)/\sqrt2$ with D the transported doublet column.
The detector receives no q. The first gain multiplies the two
columns at 3 by $\exp(iq/9)$ and $\exp(-iq/6)$ respectively.

For signs A at 12 and B at 3 predict

$$
\Pr(B=+)=3/8,\qquad E[AB]=-\sin(5q/18)/\sqrt2 .
$$

The signed mean of $-qAB$ over 768 charged trials should be
positive at one-sided Hoeffding bound below 0.01. Compare with
the above prediction and with the one inferred by substituting
the work measurement for the charge scale. Report uncertainty.
Also check the neutral arm. No selection on A.

A change $\delta$ in the second triplet clock angle gives
$P(B=+)=3/8-\sqrt{w(1-w)}\sin(\delta)/4$ even with an arbitrary
central phase. Locate that threshold with 16 detector bisections
per q, each a full settlement. Report the corresponding fractional
turn change on the branch with nominal rate in [0,2] and an
additive calibration error of 0.001 as well as $10^{-9}$. Compare
with suppressing the second turn. The free reference clock counts
$\pi/(6\ln3)$ per active write. A rate per write and a rate per
unit of independently calibrated proper time are separate tests.
