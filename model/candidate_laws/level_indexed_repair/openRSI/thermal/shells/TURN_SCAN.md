# A dark setting from five local frequency scans

**2a and 2b · OW-26/27 · bounded Level 202 opening 1486.** On the [seven purchases](SIX_FRINGES.md) the signed records leave every turn count unbounded. Even finitely many fixed phase stops, measured to nonzero tolerance, need not give an upper bound. A different measurement can bypass that ambiguity. Randomly vary the **strength** of a local two-level transition and keep its setting with the answer. Two averages recover the whole squared angle, including missed turns. Five such scans predict a setting at 19 on trial 3 where the normalized squared contrast should be zero. No laboratory needs the frequency or the elapsed time in the other laboratory's units.

[Signed books](crossed.json.gz) · [Delivered reports](crossed_reports.json.gz) · [Order and arithmetic checks](turn_scan.py)

## What is missing from the books?

Use the seven grants in [the original order](SIX_FRINGES.md#three-equalities-at-21) from first clearance, command, shift and route zero, thresholds 113 and 118. Fresh copies clear after a single grant. Test the intake priorities separately. At 19 and 40 identify receipts across preparations whenever the station, local ordinal and **immediately preceding** opposite mark coincide. At the first receipt use a blank mark. This deliberately asks for the same local date given that much common information.

The [replay](turn_scan.py) traces the latest reachable endpoint receipts by matching signed payments. Join each receipt to its local successor and to every receipt reporting it as the latest peer receipt since the opening. For either priority the 3,288 endpoint receipts give 2,554 distinct keys. Their directed graph has no cycle. Longest path ranks starting at one reach 372. All fourteen terminal keys are distinct and have no successors.

Give each station on each purchase **any** proposed positive duration T between matched cuts. Choose local units making all these numbers greater than two. Choose B greater than two and every ratio of two such T values. At nonterminal keys use date $B^{r-374}$ in that station's units for rank r. Give each terminal key date $T/2$. Comparing by the fraction of each exposure, every edge stays strict. The other signed events fit in order by inserting them after their latest dated ancestors and before their earliest dated descendants. There is room between the endpoints and both cuts. This retrospective assignment works even under the common-key requirement. Including uncalibrated observers with arbitrary whole durations does not fix the gaps. Their intermediate events can be inserted in the same fractional order.

Moreover any admissible schedule survives a common dilation of all durations, including under the stationary ratio hypothesis. Consider any finite menu of tests built from finite-dimensional, time-independent free evolutions between record-triggered operations and fixed preparation, control and readout maps. Include every branch of a finite adaptive protocol. For all eigenangles on all the free stretches, expressed in turns, collect the finite vector v. There are arbitrarily large integers h with $hv$ arbitrarily close to an integer vector. Partition the unit cube in dimension d into $m^d$ equal boxes and take the difference between two of the first $m^d+1$ multiples in the same box modulo one. If only bounded differences occur as m grows, one is an exact period and all its multiples work. Dilation by $1+h$ thus reproduces every probability arbitrarily closely by continuity. These tests alone cannot place a stable finite upper bound on the turn count. A fixed delay in external units or an independently observed irreversible response would change the assumptions.

## Measure two averages from the same stops

Use the same matched cuts and local transition as in the [interference experiment](SIX_FRINGES.md#a-different-test-with-finite-resolution). On a fresh copy draw a dimensionless setting s uniformly from zero to one, independently of the exposure. Require the gap in angular frequency to be $s\omega_i$ for the duration, with the full strength $\omega_i\gt 0$ fixed at station i across trials. The two laboratories can have unrelated strengths. A known attenuation common to the scans and final test is allowed. No external timing standard is needed. Calibrate linearity, zero, the initial superposition, the readout and the absence of changes to the exposure. These are supplied apparatus conditions.

At the first cut prepare the balanced superposition of the two levels. At the second cut measure return to that superposition against a stored phase reference. Record $Z=+1$ on return and $-1$ otherwise. At station i on trial j write $x=\omega_i T_{ij}$. Then $\mathbb E[Z|s]=\cos(sx)$. On repeated matched copies form

```math
C=\mathbb E Z,\qquad D=3\,\mathbb E[(1-s)^2 Z].
```

Integrating over the random setting gives $C=\sin(x)/x$. Integrate the second derivative of $\cos(sx)$ against $(1-s)^2$ twice by parts. The endpoint terms give

```math
x^2D=6(1-C),\qquad X:=\frac{6(1-C)}{D}=x^2 .
```

For $x\gt 0$ one has $C\lt 1$ and $D\gt 0$. The identity uses all windings. An unknown distribution of durations cannot in general be replaced by its mean. The two averages must refer to the same fixed exposure in repeated preparations.

## A prediction before opening the sixth record

At 19 and 40 take both scans on trials 0 and 1. On trial 3 take only 40's. The three equalities at 21 imply the [stationary progression](SIX_FRINGES.md#three-equalities-at-21) when the squared durations are separate responses to the three receipt counts up to a common multiplier per trial, their rank is at most two, 19's response increases and 40 distinguishes 300 from 372. The constant strength ratio cancels. Hence the squared angle at 19 on trial 3 must equal

```math
P=X_{40,3}\left(3\frac{X_{19,1}}{X_{40,1}}-2\frac{X_{19,0}}{X_{40,0}}\right).
```

If the bracket is nonpositive, positive durations already contradict the comparison. Otherwise set $s_{\ast}=\pi/\sqrt P$ if it lies in the available range. Predict zero normalized squared contrast on the reserved trial using the balanced split, active and stored paths and [external reference](../../clock/VISIBILITY.md). If the predicted angle is smaller than a half-turn use the full setting instead and predict $\cos^2(\sqrt P/2)$. An independent sixth scan can test $X_{19,3}=P$ directly. If using the original full-strength fringe, the inferred turn count is $\sqrt X/(2\pi)$, so the [half-turn windows](SIX_FRINGES.md#a-different-test-with-finite-resolution) can also be tested.

**Experimental errors.** Enclose C and D jointly. If $D_{\min}\gt 0$ use $6(1-C_{\max})/D_{\max}$ through $6(1-C_{\min})/D_{\min}$, intersecting with nonnegative values. Propagate intervals through the displayed prediction. If the implemented setting times the allowed $\sqrt P$ stays within one percent of $\pi$, squared contrast is below $1/4000$ before reference and readout errors. This follows from $\sin^2 t\le t^2$. A denominator compatible with zero can leave the answer unresolved.

Five scans with n independent samples each give simultaneous absolute sampling error at most e for all ten averages except with probability at most $20\exp(-ne^2/18)$ by the bounded-variable tail inequality, since the sample terms lie in $[-1,1]$ and $[-3,3]$. If the actual strength fraction on $[0,1]$ differs from uniform by total variation at most t and the recorded fraction differs from the actual one by at most h, add $2t$ for C and $6t+6h$ for D. This uses the range bounds and the Lipschitz constant of the weight. A fixed finite grid has total variation one from uniform. Replacing the physical continuous randomization by such a grid without a frequency bound reinstates the recurrence problem. Finite sampling of a continuous device is a different assumption.

## A gain-independent threshold for the count proposal

Suppose the six measured squared angles on trials 0, 1, 3 are all within relative error $0\le e\lt 1$ of fixed positive multiples of the **squared receipt counts**, with one free multiplier per station. At 19 the counts are 108, 132, 180. At 40 all are 300. The progression requires

```math
(1-e)^2(2\cdot108^2+180^2)\le(1+e)^2\,3\cdot132^2,\qquad e\ge\frac{\sqrt{129}-11}{\sqrt{129}+11}>0.016004 .
```

This bound is sharp for these six ratios. In the two outer trials take 19 at its low endpoint and 40 at its high endpoint. Reverse these choices on trial 1. At equality the line through the two outer ratios agrees with the middle one and is proportional to $L-67.5$ at fixed R. Thus $U=L-67.5,V=R,W=C-9(67.5)/8$ work on the seven, choosing the common scales to match the desired absolute readings at 40 and the station gains to match the line. This is an algebraic consistency witness. The new experiment has not been performed. The archive establishes counts and order, while proper exposure matching, the controllable transition and optical calibration remain open.

Run **python3 -IBS turn_scan.py**.
