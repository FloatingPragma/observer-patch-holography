# One electrical calibration predicts the signs of moving clocks

**Observer 0 on a single random 1,280-home Thread sphere can use the
opening meters to predict a pattern across 127 release signs.** Removing
the contribution of movements of the opposite charge from the longitudinal
electric response worsens that prediction. The same test on eight new
320-home spheres also clears the planned threshold. This is an electrical
phase comparison. It leaves the proper duration of a flight open.

[Plan](PHASE_PLAN.md) · [Full bookings](phase_view/manifest.json) ·
[Forecasts before scoring](calibration.json) · [Every score](phase.json)
· [First reader](phase.py) · [Independent reader](phase_check.py)
· [Replay](REPLAY.md)

## 1 · What ran

The experiment used unmodified [Thread](../law.py) from random initialization
through consent and verified version delivery on **all nine starts**.
For L3-1563001 this took 300 active writes with 191 strict repairs.
The other eight settled in 24 to 117 writes. At seal 0 and the last
home (1279 or 319) have identical active reports. They read the same
history once. The measurements include reports from other homes.
The reference interval at each origin is $\pi/(6\log 3)$ per active
write. The shared labels align protocol comparisons.

This test followed [an exploratory comparison](CROSS.md) on other starts.
We fixed the new design in `01f74918a` and recorded the
[probabilities](calibration.json) in `325914f7c` before attaching the
detector signs. The forecasts use the first 22 active labels under
the [same selection](README.md). Every released hand gets the
settings along its path. An electrical calibration can use the whole
window, including labels later than a particular release. This is a
retrospective reading at seal. No advance reception is assumed.

## 2a · Transfer from one instrument to another

On each start retain one number $g$ estimated from opening averages.
The released hands never enter this estimate. Let $D$ have $+1$ at the
lower home of a seam and $-1$ at the other. Let $j_r$ be the recorded
lower gains in write $r$ and let $P=D^\top(DD^\top)^+D$ be the
orthogonal projection onto gradients. Use closes with a following
opening. Put $x_t=\sum_{r\le t}Pj_r$ and let $y_t$ be the **next**
opening averages. Centre each seam in time, denoted by a tilde. Then

$$
 g=\frac{\langle\tilde x,\tilde y\rangle}{\|\tilde x\|^2},
 \qquad {\rm SE}(g)=\frac{\sqrt3}{\|\tilde x\|}.
$$

This follows from the [meter comparison](CURRENT.md) with one common
coefficient. The opening differences determine the offer directions
and pulses. The opening **average noise** is independent of those
differences and of the later trajectory in the specified Gaussian
apparatus. We keep the whole calibrated prediction at its observed
gain, including its uncertainty as an estimator. No parameter was
chosen by the signs. The test below conditions on the measured
calibration. It compares fixed rivals and gives no interval for a
jointly unknown coupling in all of them.

### Why this changes a detector probability

In the supplied [connection](../../unison_loom/connection.py)
$Y=i\,{\rm diag}(1/3,1/3,1/3,-1/2,-1/2)$ commutes with every port
and link. A gradient added along $Y$ has zero oriented sum on each
closed loop. The central factors cancel in each loop product and
each of its cyclic reorderings. This leaves the entire loop force
unchanged. The drift multiplies a link by $\exp(Y\,\delta E/3)$
for a scalar electric difference $\delta E$. Induction gives a
simple expression for a change $\Delta j_r$ consisting of gradients.
At the start of write $t$ the relative phase of triplet to doublet
differs on a forward crossing of edge $e$ by

$$
 \Delta\phi_{t,e}=\frac5{18}\sum_{r<t}(t-r)\Delta j_{r,e}.
$$

The factor is the difference of the two charges times the drift step.
A reverse crossing negates the angle. The kick at the close of a
write can first act on the **next** write. Sum over crossings of
the observed hand through the last slot of its release write, including
any neutral tail. If the reference amplitudes at the two detector
components are $a,b$ with the recorded detector convention folded
into $b$, the positive probability becomes
$|a\exp(i\sum\Delta\phi)+b|^2/2$. Only the full endpoint comparison is
measurable. A change of local phase convention must transform the
preparation, turns and detector too. The spatial projection is a
calculation on records available at seal. It gives no instantaneous
physical channel across the screen.

For the calibrated forecast take $\Delta j_r=(g-1)Pj_r$. The first
two rivals take $-Pj_r$ or $-Pj_r^{\rm opp}$. Here the opposite
current counts **every** transfer of the other kind of discrepancy
meeting a single, even on tracks with no selected sign. A cancellation
counts in the total, never in the opposite movement term. The third
rival omits the entire opposite movement kick, which generally changes
circulation. Recompute its loop dynamics. In all cases keep the
recorded appointments and pulses. These are conditional predictions
on one law. A law with different impulses could also change future
appointments.

A separate [full matrix calculation](phase_check.py) carries all homes
through seven link updates in parallel without this phase reduction.
It uses spectral projection instead of solving the reduced Laplacian.
The largest probability discrepancy is below $1.05\times10^{-13}$.
[Controls](test_phase.py) change static meter offsets and zero the
averages while retaining every opening difference. In the latter
control the gain vanishes and the forecast becomes the first rival.

## 2a · What came out

All nine gains include one and exclude zero at five conditional
standard errors. The table gives **one** standard error. Score the
probability assigned to the actual sign. Each entry on the right is
the sum of log ratios favouring the meter prediction, with $10^{-7}$
subtracted upstairs and added downstairs on each read.

| Start | Gain | Positive / total | Omit longitudinal | Omit opposite longitudinal | Omit opposite kick |
|---|---:|---:|---:|---:|---:|
| L3-1563001 | 0.974 ± 0.047 | 25 / 127 | 16.865 | 7.147 | 10.521 |
| L2-1562001 | 1.061 ± 0.101 | 4 / 21 | 1.353 | 0.105 | 0.108 |
| L2-1562002 | 1.040 ± 0.097 | 5 / 23 | 0.474 | 0.627 | 0.195 |
| L2-1562003 | 0.981 ± 0.093 | 7 / 34 | 3.354 | 2.922 | 2.441 |
| L2-1562004 | 1.084 ± 0.102 | 5 / 28 | −1.720 | −1.034 | −1.869 |
| L2-1562005 | 1.180 ± 0.087 | 2 / 21 | 3.687 | 4.562 | 0.460 |
| L2-1562006 | 1.141 ± 0.094 | 5 / 33 | 2.352 | 0.943 | 3.052 |
| L2-1562007 | 0.911 ± 0.092 | 4 / 25 | 0.615 | 5.171 | 2.674 |
| L2-1562008 | 0.857 ± 0.102 | 9 / 32 | 1.408 | −0.433 | 1.440 |
| **L2 pooled** | Per start | **41 / 217** | **11.524** | **12.863** | **8.502** |

All six planned panel scores exceed $\log(600)=6.397$. Conditional
on settings and the meter calibration, each product has expectation
at most one under its specified joint rival, assuming independent
read draws and the stated numerical accuracy. Markov's inequality
and a union bound give family probability at most 0.01. The two
nominal count checks give tails about 0.613 and 1. The calibrated
forecasts expect 27.73 and 40.73 positives. Relative to fixed unit
gain the log scores are −0.235 and +0.866. Neither calibration has
a clear advantage over the other.

**Scope matters.** L2-1562004 favours all three rivals individually.
For opposite longitudinal removal the L3 log scores are 0.445 at
vacancy detectors and 6.702 at doubles. The L2 scores are 5.228
and 7.635. Keeping only targets without a like encounter gives
2.561 on 48 L3 signs and 0.190 on 70 L2 signs. The main comparison
uses the hand routing prescribed at like encounters. It does not
separately establish either direction in isolation or a distinguishable
particle identity through a meeting.

## 2b · What still has to be measured

One signed current accounts for the longitudinal meter reading and
improves the prediction of a different instrument under these
calibrations. The [path comparison](WORK.md) bounds one part of the electric
kinetic cost. The signs demonstrate sensitivity to a phase difference.
The algebra of the five levels and the current term are built into
Thread. A classical device carrying the same amplitudes and sampling
the same answers passes the same test. A phase change caused by a
charge-dependent interaction supplies no universal proper-time
shift. A gravity test needs an independently measured energy or
entropy source and a prediction for changes of range, bearing or
clock that survives the electrical explanation. The [same-sphere bounds](RATE.md), [guided clock checks](../turnaround/RATES.md)
and [optical constraints](../radial/CONES.md) leave those premises open.
