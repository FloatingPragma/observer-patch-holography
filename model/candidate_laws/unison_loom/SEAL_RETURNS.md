# Can a vacancy carry the same clock in flight and at rest?

**2b · Two returns rule out a first-turn interpretation of
the exact sign law under specified timing assumptions.**
The calculation is local to L2-9093. A single extra turn
restores the probabilities on the fractional placement.
These are statements about measurement distributions. The
few recorded signs cannot resolve the probability differences
derived here.

[Stationary signs and custody](SEAL_CLOCK.md) · [Reader](seal_returns.py)
· [Checks](test_seal_clock.py) · [Finite implications](SealClock.lean)

## 2a · Find the returns before using the signs

Follow the [isolated load chains](flight.py) that receivers
0 and 319 can compare. End a chain whenever two loads other
than singles meet, including two vacancies. Require a trip
from one home to another and back in two consecutive writes,
a newly prepared or reset hand on each leg and analyser margin
\(m>10^{-4}\) below. Use the [active transport](TRAVEL.md)
through write 52 or the earlier stop.

The four 320-home runs in booking order give 9, 15, 14 and
16 trips. Only two belong to chains that continue without an
ambiguous contact through settlement. Both are vacancies on
L2-9093. Reversing the contact order among independent
appointments gives the same chains.

| First label and home | Route at boundaries | Arrival labels | Signs | Nominal plus probabilities | Home at 44 |
| --- | --- | --- | --- | --- | --- |
| 24 at 298 | 301 → 293 → 301 | 30, 31 | +,+ | 0.23294, 0.11539 | 274 |
| 36 at 313 | 82 → 83 → 82 | 38, 39 | −,− | 0.23029, 0.03869 | 20 |

The reset destroys phase memory on arrival. The comparison
follows the uninterrupted vacancy reports and tests a **rate**
shared across resets. It establishes neither an unbroken
coherent state nor a particle species.

## 2b · Fix the rate with stationary vacancies

Use four local terminal records from the same history.
Homes 274, 13, 199 and 20 all report plus at their respective
labels 66, 66, 67 and 68. All four reset on write 44.
The following identification needs the **probabilities**
of their readings. Four plus signs alone do not supply them.

Assume comoving homes and one rest period per delivery
update. Give every vacancy the same intrinsic nonnegative
rate w. With D updates the even and odd analyser probabilities
are \((1+\cos Dw)/2\) and \((1-\sin Dw)/2\).
Set \(\theta=\pi/6\) and \(b=(w-\theta)/(2\pi)\).
Matching the two bases at D = 22 requires \(22b=k\) integral.
The odd basis at D = 23 gives \(23b=n\) or \(n-10/3\).
Thus \(23k=22n\) or \(69k=66n-220\). The latter is
impossible modulo three. The former makes b integral.
Through one turn \(0\le w\le2\pi\) only \(\theta\) remains.

## 2b · Leave the intermediate time free

Assume a spatially flat comoving description with positive
scale. Let the two boundary events at the starting home span
two comoving periods. The intermediate event at a distinct
comoving home can occur at any fixed intervening time.
Allow accelerated timelike paths between these events.
One leg has comoving duration at most one and strictly
smaller proper duration because its displacement is nonzero.
Thus at \(w=\theta\) its accumulated phase has magnitude
strictly below \(\theta\), even allowing reversal.

For each leg write \(c=X+iY\) in the sign probability.
On \([-\theta,\theta]\) the derivative
\(Y\cos\phi-X\sin\phi\) has constant sign and magnitude at least

\[
 m=|Y|\cos\theta-|X|\sin\theta .
\]

On the first return the two margins exceed 0.107 and 0.186.
On the second they exceed 0.136 and 0.098. Whichever leg is
short, the plus probability differs from the native value
on that leg. This also covers mixtures of paths at fixed
events. Randomizing the intermediate event across trials
could change which leg is short and is outside this argument.

**Size of the difference.** On the two [tested placements](ROUTE_CLOCK.md)
take the smaller separation d and a scale at least 0.998.
In comoving time the integrated speed on the short leg is
at least \(0.998d\). Concavity of \(\sqrt{1-v^2}\) bounds
its proper duration by \(s=\sqrt{1-(0.998d)^2}\).
At each w bound the largest absolute probability change
from below by the maximum of the four terminal changes and
\(\min(m_1,m_2)[\theta-sw]_+\). The latter term uses
monotonicity only where the bracket is positive.
All five functions have Lipschitz constant at most 12.
Use 262,144 equal cells on the first turn and subtract
\(12\pi/262144+10^{-8}\) from the smallest midpoint value.
The floating point lower bounds are 0.00333 at d ≈ 0.34840
and 0.00506 at d ≈ 0.44057.

## 2b · One more turn is sufficient

Use the steady [fractional placement](TRAVEL_CLOCK.md).
Set \(w=13\theta=\theta+2\pi\). For each active hand leg
let the proper duration be \(1/13\) of the comoving duration.
The required speed is \(\sqrt{168}/13\). The verified
displacements are below 0.8 times the slot duration,
so two equal straight segments meeting at a transverse
midpoint offset attain that speed. Allow an impulse there
and at each appointment. Every active write contributes
\(\theta\), including those in a silent interval. During
delivery keep each hand at home. Its extra D turns are
invisible at seal. Adjacent homes can exchange messages
within a steady period by the same leg bounds through
their common appointment.

This comparison supplies the bends and the transition to
rest without an observed impulse or an energy bill. It
keeps the active sign law and terminal sign law. It leaves
the time cost of consent open. An independent duration
inside a period or a restriction on the permitted motion
would test it. No rest energy follows on either branch.
