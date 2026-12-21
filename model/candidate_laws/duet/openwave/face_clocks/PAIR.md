# Two opposite signs and one work measurement

Duet L0 · 1 and 2a · OW-02, OW-03 and OW-30

**The work comparison predicts a sum of .125 radians per ready
mark.** Fitting the two travellers separately gives .0625 for each.
A diagnostic shift gives .078125 and .046875. The sum conceals
that change. The individual detector readings reveal it.

[Calculation](pair.py) · [Ledger records and inferred steps](pair.json)
· [Phase inversion](PHASE.md) · [Earlier price comparison](../free_age/PRICE_CALIBRATION.md).
Run from the repository root with

~~~sh
python -B -m model.candidate_laws.duet.openwave.face_clocks.pair
~~~

## A control on the same edge from the same preparation

Use both signs and both [placements](SETTLE.md). After the launch
and two consecutive face meetings, compare two positive
continuations in the free process. The script follows one allowed
branch of each, checking positive probabilities for all answers.
No selected continuation is used to estimate a frequency.

* In the first, 6 and 15 cancel immediately. At the two homes the
  reserves change from $(3,3)$ to $(3.5,3.5)$.
* In the second, 6 refunds to 0. A reserve half travels 0→6→15.
  Now 6 is single and 15 carries the opposite sign. Use the same
  6–15 load setting. The opposite sign moves to 6 and the two
  reserves change from $(3.5,3.5)$ to $(3,3)$. A hold instead
  would leave the entire bill unchanged.

Both active comparisons write the same signed unit on the blank
6–15 edge. The endpoints report a difference of $1-(-1)=2$ work
units. In the second continuation cancellation on 0–6 followed
by one more reserve half going 0→6→15 makes **every** load,
reserve and signed seam identical to the first continuation.
The hand and event histories can still differ.

The two comparisons enter at different prices. Interpreting the
difference as released pair work uses the [registered common seam
cost](../../SPEC.md) and additive reserve accounting. A fixed
price offset cannot affect a change in reserve, and both input
reserves are equal within each event. The earlier [matched-price
comparison](../free_age/PAYMENT.md) checks the difference in a
separate preparation. This exercise supplies no recoil calibration.

## Predict the sum before measuring either phase

Use the same opening, **before imposing a successful launch**.
On a calibration subset the first question touching either 0 or 6
is on face 5. Such a question need not get joint approval. All
answers enter the marginals. Intervening unrelated questions leave
the upper readiness at 15 unchanged. The calculated ready rates
at 0, 6 and 15 are respectively

$$
g=.803522574,\qquad d=.946368855,\qquad f=.976409827 .
$$

Homes 6 and 15 have upper hands and a half-unit price difference.
This gives $b=2\log(f/d)=.0625$ per reserve unit. At the same
price 0 and 6 compare a ground and an upper hand. Use the
[separate blank calibration](../RETURN_CALIBRATION.md) for
the principal ground-to-upper phase step $\delta=.163627124$.
The conversion is $\kappa=\delta/\log(d/g)=1$ to the calculation's
precision. This uses a different transition, the common score scale
and the small-angle branch. It does not use either moving sign's beat.

The test hypothesis is that the two unsigned steps add to
$\kappa b$ times the released pair work. This predicts .125.
Use separate double and vacancy transfer matrices. Within each
sign subtract the transfer with the extra loss from the transfer
without it, in the common detector basis for those two placements.
Read the absolute argument of its complex eigenvalues. This
measurement does not impose equality between signs. Each gives
.0625. The sum is a comparison across preparations, with one
ready mark counted at each traveller. Neither a joint two-particle
oscillation nor synchronized proper times have been measured.

## Which ambiguity survives?

Changing the work assigned to one sign by $+\lambda$ and to its
opposite by $-\lambda$ leaves the pair sum unchanged. For a test
with $\lambda=1/4$, add the corresponding opposite relative phases
$\pm\kappa b/4$ on interior ready answers. Keep the two face
filters, terminal instrument, prices and offer mechanism fixed.
Both inferred steps change while their sum stays at .125.
The largest absolute change in a terminal probability lies between
$8.6\times10^{-7}$ and $1.5\times10^{-6}$ in each panel. These
probabilities are numerical evaluations. The [finite sample](SAMPLE.md)
does not resolve them.

This distinguishes a charge offset **if it changes the observed
relative phase by the specified amount**. A shift multiplying a
whole hand by a common phase cancels in each outcome probability.
A charge-dependent energy convention with no relative phase
coupling likewise survives. The [rest-frequency claim](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
still needs an independent inertial mass, proper time and a reason
to identify this transition with rest energy. A single carried
oscillator with the declared price and phase coefficients fits.
