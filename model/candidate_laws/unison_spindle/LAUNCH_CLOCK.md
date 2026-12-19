# Can the hand and the field time the same event?

**They agree to within a write in the tested comparison.**
Use the [launch identified by the distant loop reports](LAUNCH.md).
On 3,440 hands that cross once, the signs favour sampling the
link at the recorded interaction over sampling it one write
earlier or later. Smaller shifts still fit.

**The proposed radius fails a separate clock test.** Give a
stationary home the radius of its opening survey coordinate.
The resulting de Sitter clock rates lose to equal clock steps
on all 24 tested ways of assigning a home along the launch.
The result depends on what a write means for a stationary clock.

[Active records](manifest.json) · [Two phase angles](CLOCK.md)
· [Crossing reader](launch_time.py) · [Timing results](launch_time.json)
· [Stationary clocks](launch_radius.py) · [Radius results](launch_radius.json)
· [Independent evolution](test_launch.py) · [Replay](README.md#replay)

## 1 · Preparation and named records

Use the same eight [Spindle settlements](README.md).
Receivers 0 and 79 or 0 and 319 compare origin records after
delivery. They can reconstruct which hand crossed from its own
home to another, which opening turns it received and when
it was read. Every crossing triggers a read and reset at both
ends by the close of that write. Earlier silent writes on this
hand therefore took place at its original home.

The sign likelihood uses the calibrated five-level hand and
the two projector frames. A local free turn with low angle
$\theta$ has high angle $\rho\theta$, with
$\rho=(3+\sqrt5)/2$. The low angle is $\pi/6$ in the ordinary
calibration. The supplied reference proportional to $3^{-G}$
makes this a modular increment $\pi/(6\log 3)$ at the hand.
This phase convention alone supplies no proper second,
clock synchronization or cosmological time zero.

## 2a · How closely does a moving hand track the interaction?

Choose the opening solution with higher distant loop likelihood
on each history. The eight choices match the actual settings.
The loop answers never enter the hand likelihood. Use the
interior writes from 2 through one before the earlier of 24 and
the stop. Require both ends at corner distance at least two from
the launch and exactly one crossing of that hand in the write.
Of 3,440 signs, 1,956 follow at least one waiting write.
For example, on L2-6093 the hand from 176 crosses contact 15
to 192 on write 2 after two local turns. The reader traces
it through the preceding pulses and the remaining pulses at 192.

Hold the transfer words and contrast settings fixed. Change two
parameters together.

* $\tau$ moves the sampling of the transporting link by up to
  one write either way. Between adjacent labels use constant
  generator drift. For $\tau<0$ use the previous drift, for
  $\tau>0$ the following one. A positive offset is a timing
  control that can use later information.
* $f$ multiplies the final free turn, before the contacts of
  the terminal write. Use $0\le f\le2$. Keep all preceding
  turns at their calibrated rate.

For fixed sign settings diagonalize the Hermitian drift generator
and resolve the hand into its three free frequencies. The plus
amplitude on either side of zero has the form

$$
A(\tau,f)=\sum_{j=1}^5\sum_{k=1}^3
C_{jk}\exp(i\omega_j\tau+i\nu_k f),
\qquad \nu=-(\pi/6)(0,1,\rho).
$$

The coefficients include the measured pulses, the crossing
orientation and the receiver's analyser. The sign probabilities
are $|A|^2$ and $1-|A|^2$. An independent calculation carries
all hands directly, including hands with multiple crossings,
and checks the selected probabilities.

| Control | Log likelihood gain for ordinary timing |
|---|---:|
| Use the other launch at ordinary timing | 19.72 |
| Sample the link one write earlier | 38.81 |
| Sample it one write later | 39.92 |
| Stop the last free turn | 406.86 |
| Double the last free turn | 410.73 |

For the grid of continuous possibilities described below, every
retained pair lies in the following outer rectangle.

$$
-0.6171875\le\tau\le0.3515625,\qquad
0.8203125\le f\le1.109375 .
$$

The ordinary pair $(0,1)$ is retained. The rectangle encloses
the compatible region. Its corners need not fit. The two
parameters refer to common offsets on all the selected hands.
In particular this test gives no evidence of a required time
dilation. To interpret $f=\sqrt{1-v^2/c^2}$ would require
identifying the terminal free turn with the proper duration
of an inertial trip over a known coordinate interval.
The records here supply no such velocity or distance. The
[continuous route test](COAST.md) and [extra-turn ambiguity](WINDING.md)
remain relevant.

## 2b · Does the survey radius predict the stationary clock?

The [static patch theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1775)
requires a proper ruler and a relative clock rate. Test a specific
physical identification of the [survey](LABELLED_RULER.md).
Put home 0 at the centre of its own chart. For each opening
$x=(x_0,\mathbf x)$ use the hemisphere containing it and try

$$
r/R=b|\mathbf x|,\qquad
N=\sqrt{1-b^2(1-x_0^2)},\qquad \theta_{\rm home}=N\theta_{\rm centre}.
$$

Here $R$ is the de Sitter radius, $r$ the proposed areal
radius and $b=1$ the full assignment. Assume that the chosen
station stays there, that each matched write spans the same
central static time and that its hand accumulates the free
turn before any exchange. These are hypotheses. The survey
uses instrument settings. It supplies no station by definition.

Use all 360 disjoint opening triples. Along each oriented path
choose one of its four homes, reserving 0 and never giving a
home two radii. Process corners in address order. To claim an
occupied address, first try to move its occupant to another
permitted home. Use the same path priority throughout.
The primary order is start to finish. The other 23 permutations
test sensitivity to this convention. None uses the signs to
choose the assignment.

For each hand through active write 24 or the earlier stop,
track the home at which it began after preparation or reset.
Use that home's rate throughout its silent writes and at the
opening of its last write. Score the sign at the actual final
holder. The primary assignment covers 332 homes with at least
one read from the 360 assigned places. It supplies 1,421 signs.
The 30 signs from centre hands are outside the comparison.
The central turn is supplied or varied, never estimated from
these 30 signs.

| Test | Finding |
|---|---|
| Full assignment at $\pi/6$ | Equal steps gain 80.54 natural log units |
| Stop each selected hand | Equal steps gain 268.51 |
| Vary the central angle over $[0,\pi]$ at full radius | No retained angle |
| Vary $b$ over $[0,1]$ at $\pi/6$ | Every retained value is at most 0.40186 |
| Other priority orders with the primary order included | 1,383 to 1,465 signs. Gains at full radius range from 56.82 to 112.30 |

All 24 full-radius profiles exclude every tested central angle.
Their common upper bound on $b$ at the nominal angle is 0.40186.
These are two separate one-dimensional comparisons. Simultaneously
varying the radius scale and the central rate would be another
test. Zero radius gives the ordinary sign law exactly in the
second comparison. No positive range follows from this bound.

**Placement control.** Allow the reader to choose the most
favourable distinct homes separately on each history after
seeing the signs. Minimizing the loss over these assignments
changes 80.54 to −90.37. Such a choice can select which signs
count. It supplies no out-of-sample prediction. This reversal
limits the exclusion to the specified assignments. A different
correspondence needs a rule fixed independently of the answers.

## How the bounds were calculated

Let $Q$ be the nominal sign likelihood, $L$ the likelihood of
a candidate. Keep $Q/L\le20$. Under that candidate the expected
ratio is at most one, so the rule has at least 95% coverage
for a fixed design and calibrated conditional probabilities.
The winding branch and other settings must be fixed for this
interpretation. The archive was explored in earlier work.
The comparisons are diagnostics of these specified models.
They do not give a probability that a geometry is true.

For the two-parameter cover split at $\tau=0$. In a square of
half-width $s$, remove a global phase from each generator by
subtracting the midpoint of its spectrum. On a segment from
centre to any point, bound the first derivative norm of the
unit vector by
$r=s(\operatorname{span}(\omega)+\operatorname{span}(\nu))/2$
and the second by $r^2$. This follows from the product rule
and unitarity. For an orthogonal projector the sign probability
has second derivative bounded in magnitude by $4r^2$. Hence its
change is bounded above by its linear change plus $2r^2$.
Apply $\log(1+z)\le z$ and sum before maximizing the linear
terms. Subdivide any square that can still pass, to a final
half-width of $1/256$.

For the radius tests the angle is monotone on each interval.
Evaluate the midpoint probability and derivative with respect
to the angle. Bound the linear term by the larger endpoint
change times the derivative, taking the sign into account.
Use $r=m\rho |\Delta\theta|/2$ with hand age $m$ and the
largest possible angular departure. The same remainder gives
an upper bound on each probability. The reader bisects through
11 levels if necessary. It searches the largest radial fractions
first since zero is retained. The numerical bounds include
small rounding margins. They are floating-point checks of the
analytic inequalities.

**What would close the gap?** Identify two events of a signal
at the emitting station and its return at the same receiver,
with both clock records and an independent range calibration.
The [clock and echo proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1829)
then tests the same radius twice. The current signal supplies
dependence and relative timing. The echo and the link to a
physical source of curvature remain open.

The [sender's return test](LAUNCH_RETURN.md) changes the first
remote circulation that depends on the launch. The [clock bound](RETURN_REDSHIFT.md)
eliminates the radius and allows arbitrarily many central turns
when testing a direct light interpretation of that response.
