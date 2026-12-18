# Can an observer count the hidden turns without a faster timer?

**There are 108 candidate intervals in the settled Loom
records.** At home 42 on L2-8093 a second calibrated frequency
could distinguish the two [clock examples](APPOINTMENT_CHART.md)
at the existing seal. Its predicted chance of a matching
sign would be 1 with the ordinary rate and about 0.021
with 78 extra turns.

[Spindle](../unison_spindle/README.md) tests a different free turn with two frequencies and one read on its own settlements.

**The second read is a proposal.** The ordinary terminal
sign exists. Loom's hand has five components but only one
relative phase rate during quiet delivery. Its central turn
is the identity on three components and a single phase on
the other two. Changing the analyser of this hand, even
using its full density matrix at the seal, cannot tell
whole extra turns apart. A second transition following the
same proper time would be additional apparatus.

[Available events and proposed selections](appointment_proposal.json)
· [Calculation](appointment_proposal.py) · [Independent checks](test_appointment_proposal.py)

## 1 · Which events are already recorded?

Use the [verified deliveries](SEAL.md) on the same eight
Loom spheres. Select every owner whose last active write
caused a reset. Between that reset and the seal there is
no further port operation. Each owner knows both labels.
At the end of its D delivery writes it reads its own sign.
There is no external timing operation during the interval.
The proposal would put the additional read alongside this
one. It assumes that preparing the second oscillator at
the reset leaves the rest of the experiment unchanged.

## 2a · What would the second measurement test?

The [spacetime paper's two-frequency proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1643)
and [five-port proof](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
use two exact compensated fringes at the same elapsed time.
The five-cycle gaps $(5\pm\sqrt5)/4$ have irrational ratio
$\rho=(3+\sqrt5)/2$. Simultaneous exact zero mean deficits
force the nominal elapsed time almost surely. Loom's present
readings do not discharge these hypotheses.

For a finite test assume a separate five-cycle instrument,
normalize its lower frequency to the hand frequency and
lock the upper to that lower by the stated ratio. Calibrate
the phase of each preparation and compare the upper mode
with the prediction for the ordinary lower rate $\pi/6$.
If the true lower rate is $\pi/6+2\pi n$, the compensated
upper phase differs by $2\pi nD\rho$. For a binary fringe
measurement the probability of agreement is

$$
p_{n,D}=\cos^2(\pi nD\rho).
$$

No absolute length or SI time enters. The relative calibration
and common elapsed time are essential. A second apparatus
whose own frequency is unrelated cannot answer the question.

| D | Eligible owners | Agreement at 78 extra turns | Ideal selection | With tolerances |
|---:|---:|---:|---:|---:|
| 12 | 42 | 0.00402 | 14 | 15 |
| 22 | 50 | 0.02103 | 5 | 5 |
| 23 | 10 | 0.50935 | 7 | 8 |
| 24 | 6 | 0.98400 | 6 | 6 |

## 2b · Comparing the owners' readings

Require one common extra turn count across preparations and
conditionally independent outcomes. Take the first eligible
owners in archive and home order within each D. The selections
combine histories externally. The high readings would have to
be compared separately since even the current final signs
stay local. No pooled comparison is an individual observation.

Test the ordinary branch against every fixed integer from
1 through 78. Call the ordinary branch only if every selected
upper reading agrees. Under ideal measurement all 32 agree
with certainty on the ordinary branch. The largest probability
of all agreeing under any tested alternative is below 0.04962,
at n equal to 60. Enumerating all available count vectors
through 32 proves minimality for this particular decision,
these events, one ideal read per owner and this range of n.
The search encloses each negative log probability between
consecutive multiples of $10^{-8}$ with ball arithmetic.
It compares the sum with an enclosure of $\log 20$.
An independent calculation checks every panel of size 31.
Any smaller panel can be enlarged to 31 without increasing
the probability of all agreeing.

Allow an absolute compensated phase error of 0.01 radian
and independent sign errors up to 0.001. The probability
of disagreement before a sign error is at least
$\max(0,|\sin(\pi nD\rho)|-0.005)^2$. Use the worse of
zero and 0.001 sign error for each alternative. With 34
readings the probability of calling ordinary is at least
0.9657 there and below 0.04854 for every tested alternative.
No minimum is claimed with errors.

The finite test has no guarantee against arbitrary faster
windings, unknown variation of the rate or other changes
in the operation. Even a successful comparison would settle
a clock ambiguity. The speed of a released signal and the
response of clocks to a common gravitating source would
still need independent calibration.
