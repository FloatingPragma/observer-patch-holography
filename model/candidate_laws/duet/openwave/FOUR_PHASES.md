# Two frequencies on each clock of one return

**The traveller reads four ticks between departure and reunion.
Home reads three.** This is the prediction when home waits on
three shared questions and the travelling vacancy answers ready.
Exchanging who waits gives one tick away and six at home.
Both clocks are read through a detector at 1.

The [first home comparison](HOME_PHASE.md) allowed an arbitrarily
late solution from one phase component. In this new preparation the
two exact frequencies exclude that ambiguity during the three
questions. This uses calibrated durations for the operations
outside that window. Under a common ideal proper-time calibration,
the four-versus-three reading contradicts a timelike return to a
flat inertial home. The assumptions about those clocks and the
frame remain open.

[Experiment](four_phases.py) · [Interval calculation](home_effect.py)
· [Joint rates](four_phases.json). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.four_phases`.
The numbers are calculated probabilities of selected native
histories. The rarest tests are far beyond the available samples.

## 2a · Prepare the hand left at home

Start from the [same vacancy at 0](HOME_PHASE.md#1--launch-both-clocks).
Keep the two initial holds, departure and tag 0 on the single
received at 0. The tag prepares $(e_0+e_3)/\sqrt2$. Home 1 now
holds the vacancy. Both prices are 3. The interval starts
immediately after that shared departure.

1. Home 0 has a quiet load comparison with 6 on choice 1. Both
   answer ready. This turn populates all three scores at 0.
2. Either ask no intervening question, or match three successive
   0–1 questions on choice 0. On each, one participant waits and
   the other answers ready. Keep the same waiting home throughout.
3. Home 0 has one more ready quiet comparison with 6 or 4, on
   choice 0 or 1. This gives four analyser settings. Both answer
   ready. Each neighbour remains in the upper doublet.
4. On the next 0–1 question choose 0 with both ready. The paid
   outward edge is refunded. This shared event ends the interval.
   At 1 keep the five phase tags on the hand just received from 0.
   Sum all its work outcomes. At 0 the vacancy has returned.
5. Append the [five traveller questions](DUAL_CLOCK.md#what-happens-next)
   through cancellation. Finally match two load addresses 0–4
   and 0–6 with choice 0. Sum **all** answers on these last two.

The markers require the same earlier participants to have been
kept free of outside questions for every setting. Match each
participant's list up to its own last specified question. The
proposal law is independent of the answers. Consecutive contacts
share a participant. Summing the final marker answers leaves just
their address probabilities. To read home alone, keep the same
proposal list and sum every answer after the refund, including
actions that fail. This gives a common selection of the histories
before the two readouts. No universal sequence number is used as time.

## 1 · Calibrate the home analyser

Let $U_p^\pm$ be the Duet port turns. Take the normalized projections
of $U_0^+(e_0+e_3)$ on the three score spaces as columns of $B$.
The first quiet turn prepares this support since the preceding
filter has a scalar effect within each score. The three intervening
questions preserve the support. The reference columns and the
energy-to-phase conversion are supplied calibrations.

Let $M$ denote the ready amplitude at price 3. On the home hand
from just before the second quiet comparison the operator before
the meters at 1 is

$$
 V=L U_1^- M U_p^\pm M B,
 \qquad L=\operatorname{diag}
 (e^{i/9},e^{i/9},e^{i/9},e^{-i/6},e^{-i/6}).
$$

The negative axial turn acts at 0 **before** the exchange. The
positive signed edge at refund supplies $L$. Sum the three work
effects before reading the odd-home phase basis. For a check on
the apparatus, insert the three reference columns separately and
then their six pairwise real and imaginary superpositions at this
point in the protocol. These calibration trials use supplied
inputs. Remove the independently measured peer readiness on the
quiet comparison and the traveller's own readiness on the refund.

This gives 20 linear readings of three populations and the real
and imaginary parts of $2\rho_{ji}$ for each $i<j$. The [interval
check](home_effect.py) constructs all rows from the exact turns
and bounds the selected inverse infinity norm by 200 using a
residual smaller than one. Number the settings by peer and choice
in order $(6,0),(6,1),(4,1),(4,0)$ and tags from 0 to 4 within
each. Fit rows 0, 11, 3, 13, 5, 9, 18, 17 and 8, counting from zero.

For the actual trip use the probability of the entire part from
the second quiet comparison through each refund tag, given the
matched prefix and proposals. There is no division by the success
rate of each setting. The peer and traveller probabilities multiply
every row by a common positive factor. It disappears from

$$
 V_j=\rho_{j0}/\sqrt{\rho_{jj}\rho_{00}},\qquad j=1,2
$$

in the three-column order. Both magnitudes are one in each
preparation. Divide these complex values by those on the empty
window. With $\gamma=(3+\sqrt5)/2$, the two results are
$\exp(-it/16)$ and $\exp(-i\gamma t/16)$, where $t$ is the
home ready count within the window.

The eleven other rates test these predictions. For example row 15
reads tag 0 after choice 0 with 4. The last column uses exactly
the same inferred populations with one extra tick.

| Three-question window | Home angles | Row 15 | One extra tick |
|---|---:|---:|---:|
| Omitted | 0, 0 | .32344241 | .28307877 |
| 0 waits | 0, 0 | .28477897 | .27912762 |
| 1 waits | −.1875, −.490881 | .20928913 | .18078857 |

Three waits change the fringe amplitude even when the phase stays
fixed. The additional control with the waits reversed detects a
phase change with the same number of shared questions.

## 2a · The traveller on all twenty home outcomes

Use [the calibrated traveller detector](DUAL_CLOCK.md) separately
for each of four home settings and each refund tag. Before its
exit to 2 the single at 1 must wait once and answer ready $n=2$
times, or $n=3$ for optional port 1. Relative to tag 4, its
probability factor for a sharp score $g$ at price 3.5 is

$$
 R_g=\frac{(1-p_g)p_g^n}{(1-p_\gamma)p_\gamma^n},
 \qquad p_g=\exp[(g-3.5)/16].
$$

Use $R_1$ for tags 1 and 2, $(1+R_0)/2$ for 0 and 3, and one
for 4. The intervening axial turns preserve each score and all
tags at 2 are summed. Correct each suffix rate by this factor.
The travelling hand factors from the measured single on this
preparation. Reconstruct both coherences with the same nine
calibration rows as before. Remove the opening phases and the
known $+5/18$ upper link angle. The four axial turns on the
travelling hand cancel. Every home outcome gives the same two
corrected traveller angles within each preparation.

| Window | Traveller angles from opening | Traveller trip | Home trip |
|---|---:|---:|---:|
| Omitted | −.2500, −.654508 | 1 | 3 |
| 0 waits | −.4375, −1.145390 | 4 | 3 |
| 1 waits | −.2500, −.654508 | 1 | 6 |

The eleven other traveller rates per outcome and the eleven held
home rates per preparation give 693 checks within relative
tolerance $10^{-8}$. The receipt records all twenty home rates
and the twenty final joint rates per home outcome in the order
of the [traveller settings](DUAL_CLOCK.md#2a--read-two-phases-through-a-single-detector).
These final rates include every proposal factor and count every
miss as zero. With 0 waiting, the first held traveller answer
for the first home outcome has probability $3.71\,10^{-33}$ per
opening.

## 2b · Where the time comparison holds

Use the [two-frequency implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63)
on each clock separately. Assume one real time for its two
transitions, known references, exact gaps and no hidden phase or
setting-dependent selection. The normalized coherences must be
those of the calibrated clock on common support. With fixed
filter amplitudes, unit modulus makes each phase constant almost
surely even for a distribution of elapsed times. Two such times
differ by a whole number of periods at both gaps. Irrational
$\gamma$ forces that difference to vanish. In particular the
home window with three waits has zero elapsed material ticks.
A late return in the [single-component reading](HOME_PHASE.md)
cannot hide a nonzero duration in that window under these assumptions.

For the table subtract the three traveller ticks before and
including departure. At home add the three ready intervals for
activation, analysis and refund. These durations and additivity
are calibration assumptions. Both clocks count from just after
departure through the shared refund. An unmeasured delay at one
of those operations, a history-dependent reference or a different
unit for each role can change the inference.

For a flat inertial home the [return bound](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_thread/seat_twin/Twin.lean#L22)
requires $\tau^2+4R^2\le D^2$ at speed unit one. Four versus
three violates this even for $R=0$. To make the intervals overlap
requires relative duration tolerances at least $1/7$ on both
readings if a common tolerance is used. The other two preparations
pass this necessary inequality at zero range. No range is measured.
For deterministic clock offsets within 6,400 ticks and total phase
errors at most .001 radian per corrected angle, the [finite
estimate](DUAL_CLOCK.md#finite-errors-and-late-returns) allows
.016 tick per inferred duration with the surrounding operations
fixed. Without a time bound finite precision admits arbitrarily
late near matches. The exact result uses the law's probabilities.

**OW-03, OW-21 and OW-30.** These two material clocks disagree
with one calibrated flat return. The records alone cannot decide
among a different clock conversion, noninertial motion or curvature.
They establish neither a proper-time standard nor a rest mass.
