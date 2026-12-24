# Can a second echo return?

**2b · Shared events and 2a · measurements.** Under the matched
modular clock, send two signals one write apart to the same
comoving relay. For the second reply to reach the observer, the
*fastest* first round trip must take less than **0.01692 of a write**. The two send times can be
identified on one observer's own clock. No synchronisation with
the relay is needed. The two recorded chains below lack the
independent flight calibration.

[Comparison](echo_budget.py) · [Values](echo_budget.json) · [Checks](test_echo_budget.py)
· [Lean inequalities](ModularClock.lean) · [Matched hand](MODULAR_CLOCK.md)
· [Expansion with different clock conventions](EXPANSION.md)

The [later repair choices](LATE_SIGNAL.md) test a different
consequence of this clock. A finite limit on causal reach can
be tested even when the relay wait remains unknown.

## One observer, one relay and two messages

**1 · Preparation.** Keep [L2-6093](manifest.json), home 0 and
relay 119. Use the [verified journal chains](RELATIVISTIC_CLOCK.md)
agreed after settlement by receivers 0 and 319. In local version
numbers the two triples are \((2,11,20)\) and \((3,12,21)\).
The middle number belongs to 119. The phase hand at 119 remains
there during its one-write interval and reads plus. The endpoints
belong to home 0. These are commitment dependencies. Calling them
send, response and return is the hypothesis under test.

Use the expanding flat slicing of the [conditional chart](SKY.md).
Suppose a central proper interval of one active write corresponds
to \(\gamma\) units of the expansion time, with constant Hubble
rate. Normalize the remaining conformal interval at the first
send to one. Write d for the comoving separation in these units.
Equivalently d is the physical separation divided by the de Sitter
radius at the first send. Light moves one unit of coordinate
distance per unit conformal time. A round trip with zero turnaround
uses \(2d\) of the interval.

Let G be a lower bound on the send gap in writes and D a lower
bound on the fastest first round trip, in the same clock units.
This second bound needs a calibrated flight or independent range.
A late reply alone gives an upper bound on the fastest duration.

* The first trip requires \(1-e^{-\gamma D}\le 2d\).
* At most \(e^{-\gamma G}\) remains at the second send.
  A causal reply at finite time leaves some strictly positive
  interval, even if the reply itself is luminal.

Consequently
\[
 1 < e^{-\gamma D}+e^{-\gamma G},\qquad
 D < -\log(1-e^{-\gamma G})/\gamma.
\]
[Lean](ModularClock.lean) checks the finite implication in
**reply_budget** and **horizon**. The conformal travel rule and
clock identification are hypotheses. The bound is decreasing
in both G and positive \(\gamma\). For approximate expansion use
bounds on the fractions of conformal time remaining over the
relevant history, including the future available to the reply.
A local estimate of H alone cannot establish a future horizon.

## Apply the bound

Take \(G=1\). The L1 phase with reference odds three, no winding
and an identification of hand and optical modular parameters
gives \(\gamma=3.004549\). The remaining fraction at the second
send is 0.049561. This requires \(d<0.024781\) and \(D<0.01692\).
Even the lowest L1 endpoint in the reported outer set gives
\(D<0.02978\). These figures describe the supplied clock conversion.
They do not measure a speed or a physical expansion rate.

With \(D,G\ge1\) even \(\gamma=\log 2\) is already impossible.
The [clock sample](relativistic_clock.json) has 1,051 paired traces
away from the centre. Each has a send gap of at least one write
and a two-way ancestry lag of at least two. Treating the first
as a fastest light trip and the second as any causal round trip
to the same comoving relay therefore fails on each trace at the
matched rate. These comparisons share records.

**Control with an uncalibrated wait.** For the 18-write example
put \(a=e^{-18\gamma}, b=e^{-\gamma}\). Both trips fit at
\(d=b(1-a)/4\), about 0.012390 of the initial horizon radius.
The required conformal waits are \(1-a-2d\) and \(b(1-a)-2d\).
Both are positive, and the last return leaves \(ba>0\).
See **waiting** in Lean. The construction uses the endpoint
times, allowing the relay's intermediate clock to be uncalibrated.
It supplies neither a common turnaround rule nor a fit to the
whole network. It shows why these two return spans alone fail
to measure the flight time.

## A stationary relay is a separate hypothesis

If the relays instead stay at fixed **areal** radius, the
[static clock check](RELATIVISTIC_CLOCK.md) requires a relative
rate \(q_{13}=\operatorname{sech}(13\gamma)\) for a 13-write
one-way light range. On the pooled 1,066 sign sample its 95%
lower bound is 0.5768, rounded down. Substituting the unrounded
bound requires \(\gamma\le0.08826\) rounded up. The matched L1
value gives \(q_{13}\simeq2.18\times10^{-17}\). This comparison
assumes calibrated transport, the same central time per active
write at all homes, an alias branch, and ancestry lags as light
times. The stationary-hand subset alone gives no positive lower
bound. This check and the comoving one concern different
experiments.

**Deciding observation.** Identify the same freely comoving
reflector twice, measure the central send gap, bound the first
fastest light flight from below with a calibrated turnaround
and check for the second reply. In the matched model even a
one-write send gap and a certified 0.03-write first flight would
suffice at the stated L1 calibration. A second confirmed reply
would then falsify that joint interpretation. No independent
light return with that calibration occurs in these comparisons.
