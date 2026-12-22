# How much area change would this reading require?

**A survey can detect two transfers and miss a third variation.**
The [test at 15](README.md) separates these responses on the same
20-home preparation. An independent comparison also rules out
one class of readings of area from counts. Both conclusions concern
specified surveys. The physical choice of entropy and boundary is open.

[Plan](BRANCH.md) · [Measurements](survey.json) · [Lean implications](Survey.lean)
· [Executed branches](branches.npz) · [Receipts](branch_receipts.json)

## 1 · What the active journal can distinguish

Use [the two panels](PLAN.md). Observer 12 reads a hand on write 3.
The pulse Z affects its probability of plus. Compare only settings
within a fixed choice of X and Y. Changing X or Y can shift the
detector draw to a different position. Under Z alone the address
is fixed. At every setting run the whole sphere with the uniform at
12 set first to 0.001 and then to 0.999. The actual answers are plus
and minus in all 16 pairs. The [detector](../../unison_weave/law.py)
uses this number once, through a threshold, and resets. At fixed
other draws these two cases exhaust its possible effects. Neither
representative estimates a frequency.

Use the calibrated [clock calculation](../crossing/predict.py) on
earlier measurements. The plus probabilities are $p=0.83265548$
for Z=0 and $q=0.01459783$ for Z=1. Observer 11 reads minus on 2.
It gives the reset hand to 12 before its other contacts on 3.
This is why the later change on 11–16 leaves these probabilities
unchanged. Observers 0, 19, 11, 12, 15 and 16 agree at seal on the
same active reports in each execution.

At fixed panel, X and Y, consider all four combinations of Z and the
answer. Count a distinction once even if another observer records it.

| Home | What changes among its own active reports |
|---|---|
| 12 | Four possibilities from the pulse and sign |
| 13 | Two possibilities from the pulse |
| 11 | At X=0 the order reveals the sign on 4. At X=1 nothing changes. |
| Other 17 | Nothing changes through the last active write |

At X=1 all neighbours of 12 close single on 3. The sign has zero
coefficient on every incident edge. Reset erases its further effect
on the hand. This explains the silence at fixed pulse. The pulse also
turns 13's hand. For a change of pulse we rely on the full recorded
runs with the other draws fixed. We make no extension to fresh draws
at other detectors.

**The imports at 15 matter.** The [reader](survey.py) reconstructs
the [prefix commitments](../../unison/versions.py), including prior
neighbour reports, and verifies the last active root against the
receipts. At 15 the full prefixes agree through write 5 whenever
that write occurs. They distinguish all four possibilities on 6 in
every continuing case. The short cases stop on 4 with the same
prefix at 15. Later delivery supplies the missing reports. An observer
at seal can identify the source by reading those copies. The local
instruments themselves supply no such distinction.

## 2a · A conditional prediction at fixed volume

Vary the probability of Z=1 as $1/2+t$, keeping the detector uniform
at 12 fresh and all other draws fixed. With $H$ the binary entropy
in nats, the four local histories of 12 have entropy

$$
S(t)=H(1/2+t)+(1/2-t)H(p)+(1/2+t)H(q).
$$

The setting entropy has zero derivative at this reference.
The derivative of the whole register is $H(q)-H(p)=-0.37545646$.
The sign alone has derivative $-0.25188248$. The two answers differ
because the local offers distinguish Z. Holding the original draw
fixed instead and changing the mixture weights from 3/4 and 1/4
toward the second setting gives a slope of $\log 3$. The reference
and the variation are part of the hypothesis.

Suppose this is the source entropy, the variation is admitted at
fixed proper volume and the generalized entropy saturates a local
ceiling depending only on volume. Then the [finite theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40)
and [derivative proof](Survey.lean) require

$$
\eta A'(0)=H(p)-H(q)=0.37545646
$$

for the full register. A survey of the 18 homes outside 12 and 13
using only their own active readings at X=1 has a constant joint
distribution. Every function of that distribution has zero response.
This excludes saturation for this combination of assumptions.
The proof needs only $0.83\le p\le0.84$ and $0.01\le q\le0.02$
for the strict inequality. The detector calibration is checked
numerically outside Lean.

[Jacobson’s argument](https://arxiv.org/abs/1505.04753) concerns
vacuum entanglement in small geodesic balls. A controlled mixture
of classical reports has no automatic identification with that
entropy or the gravitational source. The experiment gives a
required response if that identification holds. It measures
neither proper volume nor gravitational coupling.

## 2b · Can counting possible causes rescue the survey?

At X=0 the sign actually reaches 11. The order of its contacts
with 16 and 12 reveals that sign even with Z hidden. Thus the sign
entropy here concerns a fact that two homes can compare locally.
Test whether one calibration of a count at 16 can give the required
response even for this smaller shared register.

Form the interval from 16's close 1 to its close 4, including both
tips. Count home closes that can both follow the first and precede
the last under the chosen dependency rule. Use the recorded partner
orders. At each contact allow both homes to inherit all possible
earlier inputs of either endpoint. Also try starting each write with
the previous neighbours' information, as the ranking uses their
reports. The [counts](ancestry.json) are the same in both panels.

| Access rule | Y=0, plus | Y=0, minus | Y=1, plus | Y=1, minus |
|---|---:|---:|---:|---:|
| Prior neighbour imports only | 10 | 10 | 10 | 10 |
| Contacts only | 22 | 33 | 25 | 34 |
| Prior neighbours then contacts | 32 | 39 | 35 | 39 |
| Also allow prior corner inputs at each close | 32 | 39 | 35 | 39 |
| All prior corner inputs before contacts | 38 | 39 | 39 | 39 |
| All current corner inputs after contacts | 42 | 42 | 41 | 41 |

The last row is a timing control. The actual loop reading on a
write uses the links entering that write. The [algorithm](ancestry.py)
uses possible dependence. It does not assert that every possible
influence is transmitted. On the [earlier 480 trials](../crossing/manifest.json)
the same first four count pairs occur as in Y=0. Within each setting
and earlier sign at 11, both answers at 12 occur while 16's own
active measurements agree through write 11.

Suppose each count $D$ receives an area $f(D)$ with a common
calibration and the area used for the variation is its expectation.
The derivative is $(p-q)(f(D_-)-f(D_+))$. Assume the two variations
are separately volume matched and use the same coupling. Both have
the same nonzero entropy derivative. For prior neighbours then
contacts, simultaneous stationarity therefore requires

$$
f(39)-f(32)=f(39)-f(35),\qquad f(32)=f(35).
$$

**Every strictly increasing conversion of this count to area fails
these two tests together.** For an affine conversion the best
possible worst residual is $3|S'|/11$, or 0.102397 nats per unit
weight for the full register and 0.068695 for the shared sign.
The [proof](Survey.lean) bounds both residuals together. Equality
is attained at effective gain $2|S'|/11$ per count. This calculation
is retrospective. It need not hold for nonlinear functions of
the entire distribution, different reference weights or a different
physical survey. Using a strictly increasing conversion of the
same count to volume would also change the volume along these paths.

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2470)
separates the inner source comparison from a slanted boundary
measurement. Here a successful next test would have to identify
a source independently through its work, measure a transverse
length or area with an independent scale, and check both it and
the proper volume in the same region. These tests leave the
physical 3+1D reconstruction open.
