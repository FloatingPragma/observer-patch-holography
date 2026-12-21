# Predicting a cancellation payment from two moving clocks

**Observer 9 infers advances of 0.16362712 and 0.10112712 radians
per ready tick of 11. Their difference predicts the log change
0.06250000 in observer 19's next reply at cancellation.** Both
probe signs give the same result. A probe prepared on the upper
level alone has the same payment with no interference contrast.

[Replay](polarity.py) · [Probabilities](polarity.json) ·
[Finite angle proof](Contrast.lean) · [Sharp launch](SHARP.md) ·
[Both signs on one route](PAIR_PHASE.md)

## 2a · What the observers compare

Use the L0 [one-lap opening](NULL.md) with three bias laps at 4.
At 14 write $n=1$ or 2 laps of sign $s=\pm1$. Launch sign $t=\pm1$
at 11 and place its opposite at 9. Keep the same reserves and
upper hands at other sites. Supply the tag-0 ray at 11,
$(e_0+i e_3)/\sqrt 2$, or replace its lower component by the unit
vector along the Cartesian third axis expressed in the triplet
frame. The latter has score one. Call these choices $g=0,1$.

Match $k=0,\ldots,4$ extra face-2 questions addressed to 7 before departure,
each with 11 ready. The face is stable. The other hands on it are
upper, so their answers leave them unchanged up to phase. Match
the approved movements 11→16→6→0→1→5 with tag 4 on each new single.
This prepares the launch. Compare the first common questions
5→19 then 19→9 on the pending local lists, both approved, with
the settings that move this sign into singles. The last contact
cancels the pair. On each matched history at 9 score +1 on phase
tag 0, −1 on 3 and zero otherwise. Sum over work outcomes, the
outputs at 19 and the retired single at 5.

The smallest probability of matching those last two contacts over
the 80 cells is $7.46694\,10^{-5}$ **per prepared launch at 5**.
It includes both readiness pairs and the address factors $13/335$
and $13/250$. It excludes the writing, launch preparation and any
selection on terminal tags. These are native probability calculations.

## 1 · Recover a tick without knowing the detector strength

Let $X_{k,s}$ be the conditional mean at 9 for one writer lap,
$Y_{k,s}$ the mean for two. In the [law](../../candidate.py) port
turns keep the two blocks separate. Before the first turn each
component in these preparations is sharp. A ready reply multiplies
the upper-to-lower ratio by a positive magnitude and a fixed phase.
Later filters, turns and the analyser act by the same linear maps
for each $k$ before normalization. The varying price contributes
only a scalar to a successful filter. The partner at 9 stays upper,
so the strict sign contributes a fixed phase. Only 5→19 encounters
the variable writing on this path. Thus for each $t,g$ the two
columns have form

$$
X_{k,s}=b_k\cos(\phi-k\delta_g-s\theta),\qquad
Y_{k,s}=b_k\cos(\phi-k\delta_g-2s\theta).
$$

Here $b_k>0$ may vary freely with $k$. A different starting phase
or detector orientation changes $\phi$. For $X_k=(X_{k,+},X_{k,-})$
put $D_{ij}=\det(X_i,X_j)$. Four **pairs** give

$$
R=\frac{D_{02}D_{13}}{D_{01}D_{23}}=4\cos^2\delta_g.
$$

The [Lean proof](Contrast.lean) allows any fixed real linear image
of the sine and cosine, scaled at each tick. The sign of
$D_{02}/D_{01}$ fixes the sign of the cosine here. The magnitude
is principal, with conjugation and whole turns unresolved. A zero
reference determinant makes this inference unavailable.

Hold out the fifth pair. The same identity shifted by a tick gives
$X_4$ parallel to $D_{13}X_2-RD_{12}X_3$. Its predicted ratio
agrees with the terminal readings within $10^{-9}$.

| Probe | Lower score | $D_{01}$ | Recovered tick | Held $X_{4,+}/X_{4,-}$ |
| --- | ---: | ---: | ---: | ---: |
| + | 0 | .019384 | .16362712 | 14.386848 |
| + | 1 | .001976 | .10112712 | .232213 |
| − | 0 | .010320 | .16362712 | .920197 |
| − | 1 | .002568 | .10112712 | 1.292397 |

Independently $(Y_{0,+}-Y_{0,-})/[2(X_{0,+}-X_{0,-})]$ gives
$\cos\theta$. The small angle is .27777778 in every panel.
The replay predicts the other differences and the sums, which
scale by $\cos(2\theta)/\cos\theta$. The work responds with
[opposite signs](NULL.md). Reversing just one probe's response
to the writer would swap its columns and reverse its determinant.
The common orientation is relative to a common forward clock.
Conjugating one clock and its writer phase together still fits.
The [joint experiment](PAIR_PHASE.md) removes separate phase origins.

## 2a and 2b · What does 19 record?

For $k=0,n=1$ replace the opposite at 9 by a single on a matched
copy. Keep the setting, hand and price. Sum **every** detector
mark on the successful contacts and read 19 on the very next
question, even if another participant waits.

| Probe at 11 | Ordinary ready rate | Strict ready rate | Log ratio |
| --- | ---: | ---: | ---: |
| Lower 0 and upper | .369247608 | .346876026 | .062500000 |
| Lower 1 and upper | .369247608 | .346876026 | .062500000 |
| Upper only | .369247608 | .346876026 | .062500000 |

Both signs of probe and writer give these values. The blank edge
costs one in either case. The strict repair releases two more units
in total, leaving 19 with one more unit and the same marginal
hand distribution. The log ratio equals the independently
[calibrated unit](NULL.md). Changing which terminal marks are
kept can change the two raw rates.

The two angles come from **different preparations**. Their difference
tests the conversion already built into Duet's ready operation.
The [sharp experiment](SHARP.md) tests the corresponding single
beat. The price alone does not identify inertial mass. These readings
give no proper flight time, universal frequency, electromagnetic
charge phase or absolute action unit. The quoted tolerances check
the arithmetic. A finite-sample angle determination remains open.
