# Does the moving pulse ring like a wave?

**2a · What observers can test.** Observer 0 receives the record
of [one mobile reserve half](row_04/README.md). Take a local mark
each time a home answers ready on a load question, including when
its partner waits. Which home holds the half at a later mark?

On two ways of counting these marks, the conditional response has
only decaying modes besides the constant one. On a scale kept out of
calibration, the recorded response after 16 and 32 marks also
distinguishes diffusion from one particular wave prediction. A
different phase observable or a physically calibrated clock could
give a different answer.

[Reader](dispersion.py) · [Records, predictions and archive hashes](dispersion.json).
Run `python -m model.candidate_laws.duet.openwave.dispersion`.
This is a retrospective calculation on the original 27,149
comparisons, with no extra runs.

## Two clocks on the same release

**1 · The applicable sector.** Single loads, zero seam readings and
upper-doublet hands persist on this preparation. The [Duet
rule](../SPEC.md) gives readiness $p=0.976410$ when empty and
$q=p\exp(-1/32)$ when holding the half. The two are independent
at a contact given those prices. A load mark never moves the half.
The probability of a particular outgoing transfer per proposal is
$m=pq/600$. Write $L$ for the Laplacian of the 30 contacts found
in the load records.

**A fixed receiver.** At home $i$ take the next mark on its own
clock. Its rate per proposal is $0.065q$ when the holder is $i$,
otherwise $0.065p$. Put these rates on a diagonal $H_i$ indexed by
the possible holders. Starting with any holder, the transition
matrix to this next mark solves

$$
K_i=H_i+(I-H_i-mL)K_i,\qquad K_i=(H_i+mL)^{-1}H_i .
$$

This accounts for the correlation between the clock and the signal.
Conjugating by $H_i^{1/2}$ gives
$(I+mH_i^{-1/2}LH_i^{-1/2})^{-1}$. The connected graph makes all
nonconstant eigenvalues strictly between zero and one. When $i$ holds
the half at a mark, its probability of holding again after $s$ marks
is $(K_i^s)_{ii}$, a positive mixture of real powers.

| Later marks | Predicted | 0 records | 13 records | All homes pooled |
| --- | ---: | ---: | ---: | ---: |
| 1 | .9316 | 103/111 | 206/214 | 1,610/1,701 |
| 16 | .3876 | 18/111 | 142/214 | 768/1,691 |
| 32 | .2095 | 23/111 | 105/214 | 461/1,668 |

These empirical fractions use every available later mark. The pooled
fractions are higher than the forecasts and the homes differ greatly.
The windows overlap, the archive stops on return to 0 via 19, and
the forecast concerns free continuation. The ratios do not have
independent binomial errors.

**A sequence of holder clocks.** Join each receipt of the half to
the next outgoing payment using that home's ticks. Keep its ready
load marks in this interval. The [agreed payment order](HISTORIES.md)
gives one sequence of **1,702** such marks across 103 legs, including
legs with no marks. Only the current holder supplies a mark, so the
rate is always $0.065q$. The same first-step argument gives

$$
K=(I+(p/39)L)^{-1}.
$$

This rate cancels the holder's readiness factor in $m$. Counting
every holder load question including waits would give $pq/39$
instead. Neither clock assumes a simultaneous sample at all homes.

## An angular test with no motion in the calibration

For a nonzero eigenvalue $\lambda$ let $F$ be the orthogonal
projector on its band scaled to diagonal one. Entry $F(x,y)$
compares a source home with a later home. It lies in $[-1,1]$ and
uses no choice of axes inside the band. Given the source $x$ at a
holder mark and the history so far, the expected comparison $s$
marks later is

$$
a_s=(1+p\lambda/39)^{-s}.
$$

This follows from $KF=(1+p\lambda/39)^{-1}F$. Calibrate $p$
separately on load questions where neither home holds the half.
There are 31,066 ready answers in 31,858 trials, giving .975140.
No transfer or angular score sets this number. The scale $\lambda=5$
is held out of calibration. The choice of scale and lags is
retrospective. They are graph labels without a momentum or distance
calibration.

Take 53 consecutive blocks of 32 mark intervals, each starting where
the last ended. Compare the source with the midpoint and end.

| Lag | Recorded mean | From empty calibration | From law | Fixed-count SE |
| --- | ---: | ---: | ---: | ---: |
| 16 | .18239 | .15186 | .15151 | .10217 |
| 32 | .08805 | .02306 | .02296 | .08646 |

The last column uses the variance under $K^s$ at each starting
home divided by 53, then takes the square root. Conditional means
and variances are identical across starting homes, so successive
centred block scores are uncorrelated at a fixed count. The column
gives a scale for comparison. It does not condition on the observed
return time or include uncertainty in the empty calibration.

## What wave reading fails?

Test the identification of this **linear conditional comparison**
with one freely evolving undamped real mode per band, sampled at
equal time intervals on this clock. For any initial velocity and
frequency, its values $1,u,v$ at lags $0,s,2s$ obey
$1+v-2cu=0$ with $c=\cos(\omega s)$, including a stable discrete
wave with a fixed phase advance. The code checks this identity
for a sine plus cosine. Duet predicts instead

$$
1+a_{2s}-2c a_s \ \ge\ (1-a_s)^2>0 .
$$

For the recorded block scores $U,V$, multiply
$1+(1+V-2cU)/4$ over successive blocks. These factors are positive
and have conditional mean one under that wave reading. The log
product is concave in $c$, so checking both endpoints gives a lower
bound over **all** real frequencies. For the table the lower bound
is 6.216 in natural logs. For a fixed test the probability of ever
crossing a product of 500 is at most $1/500$ under the hypothesis,
by stopping the nonnegative mean-one product at first crossing.
This applies to prefixes even when the final block is incomplete.
The [receipt](dispersion.json) retains all five scales and four
lags examined. At scale 5 and lag 12 the bound is negative. The
displayed score is an exploratory diagnostic on reused data.

**Could the clock hide an oscillation?** Yes. For instance,
averaging $\cos(\sqrt{p\lambda/39}\,t)$ against the density
$e^{-t}$ for $t\ge0$ gives exactly the one-mark factor. Resetting
the velocity after each independent interval gives the same powers
in the mean. This supplied timing and reset explain those means
only. They illustrate why the equal-time and free-phase assumptions
matter. On Duet itself any rotations confined to the upper doublet
leave all these readiness and payment probabilities unchanged.

## Is there a common field signal?

The [sum over later marks](GREEN.md) recovers an inverse Laplacian
from this same diffusive pulse. It also predicts the difference
between two clocks at one receiver.

**2b · Shared records and the missing comparisons.** At a payment,
write the directed reserve crossing on the corresponding edge.
With incidence matrix $D$ the expected next crossing given holder
$x$ is $D^\top e_x/3$ since the three directions are equiprobable.
Every signed pentagon $c$ satisfies $Dc=0$. Its projected increment
therefore has zero conditional mean. Actual accumulated loop scores
need not vanish. Face 4 has score $-13$ with sum of conditional
variances $64/3$ over this stopped record. The [receipt](dispersion.json)
keeps all twelve. The electric seam itself stays zero. This tests
only the reserve current and these loops.

* **OW-21.** The [cone theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L701)
  needs a displacement cone invariant under rotations and boosts.
  [Lorentz invariance of the square](../../../../Lean/Geometry/FlatLorentzVolume.lean#L44)
  assumes a boost map. Neither mark count supplies moving frames,
  calibrated ranges or a boosted electric comparison.
* **OW-29.** The [field step](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L642)
  couples the seam and face readings. [Lean's scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383)
  assumes the source-free Ampère update and includes a scalar-potential
  gradient. The graph band here is a scalar label. Identify a free
  transverse response with independent polarization and travel-time
  readings before using that implication.
* **OW-30.** The [mass shell](../../../../Lean/Geometry/MassShellKinematics.lean#L52)
  and [free plane-wave evolution](../../../../Lean/Geometry/FreeEvolutionPersistence.lean#L391)
  start with a mass and frames. The [particle paper](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1390)
  separates rest energy from the field share. An independent phase
  detector on the **same** released excitation, with calibrated clocks
  and wavelengths, could test a massive dispersion relation. A
  probability of occupancy need not equal a wave amplitude.

The [clock and field join](../../../../Lean/Geometry/CommonWorldMaxwellClockJoin.lean#L176)
requires the same measured event at each index. A clock response and
a phase measured on a different preparation do not supply that premise.

The [round trip on 0–1](TRIP_TICKS.md) compares two calibrated
phase readings with home ticks on the same histories. Even allowing
waits to count, one common additive conversion by price gives more
time to the late traveller than to home. That rules out this
conversion with a flat inertial home. The clock of the present
occupancy test has no such independent calibration.
