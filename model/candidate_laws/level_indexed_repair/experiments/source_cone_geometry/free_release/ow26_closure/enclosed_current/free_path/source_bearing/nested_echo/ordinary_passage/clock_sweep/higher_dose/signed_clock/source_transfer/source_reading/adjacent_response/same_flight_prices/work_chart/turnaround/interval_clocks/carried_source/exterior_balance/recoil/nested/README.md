# Can the same relay exchange velocities twice?

**2a and 2b · OW-26 · bounded Level 202, seed 1477.** The [single-return control](../README.md) lets equal masses exchange velocities with an approaching target. Test that explanation on the next encounter of the same relay. **Two complete exchanges fail** on a nested return with prompt turns. Equal masses with oblique scattering can still fit the five visits.

## The recorded comparison

On the [parked balance](../../README.md) at 12, the probe bought at 7 gives

$$
14\to 5\to 12\to 5\to 14
$$

starting at transfer 25. The indices locate the matched payments. The probe meets 12 only once, on the branch where 27 priced one resident work unit there. The two visits to 5 are consecutive on its receipt clock. The return to 14 comes on its next receipt. All 20 probe histories contain a window $A\to B\to C\to B\to A$ with three distinct homes. There are 149 such windows, or 37 across the six distinct routes after dropping repeats. [Replay](read.py) with `python3 -IBS read.py`.

## What the two turns imply

Suppose A coasts between dispatch and reunion with the probe. B coasts between its two turns. Use straight massive probe legs in one inertial comparison and take $c=1$. Let $P$ be the four-velocity on the first leg, $Y$ the intervening four-velocity of B, and $S$ that on the last leg. If B takes the incoming velocity and passes it to the next outgoing unit, $P=Y=S$. With prompt turns at B these pieces form one straight line leaving A and meeting A again. That is impossible at a nonzero outward distance. No initial comotion, guessed return angle, clock conversion or prescription for C enters this exclusion.

There is a finite bound. In A's coast frame let the first impact be at distance $d>0$ after fraction $x$ of A's elapsed time $T$. Put $D=d/(cT)$. Allow handling at both B encounters, and bound the magnitude of B's **net spatial displacement during those two handling intervals** by $HcT$, with $H<D$. In particular any duration of storage stationary in this frame gives $H=0$.

The outward speed in units of $c$ is $D/x$. After removing the storage displacements, the remaining chord along $Y,S$ has backward radial speed at least $(D-H)/(1-x)$. Its velocity is a time-weighted average of those two velocities. One must have at least that backward component. Relative rapidity from $P$ to that velocity is at least the sum of the outward and backward radial rapidities, since transverse motion only increases that relative Lorentz factor. The rapidity triangle inequality and convexity give

$$
\rho(P,Y)+\rho(Y,S)
\ge \operatorname{atanh}(D/x)+\operatorname{atanh}((D-H)/(1-x))
\ge 2\operatorname{atanh}(2(D-H)).
$$

For the last inequality replace $D$ by $D-H$ in the first term and use $1/x+1/(1-x)\ge4$. Thus at one of the two local encounters at B the relative speed of the supposed exchanged velocities is at least $2c(D-H)$. Exact exchange twice would require a net displacement during handling **greater** than $d$, since both free pieces after the first impact would continue forward. The records give the contacts but do not yet measure this displacement.

## An equal-mass control with genuine deflection

Keep prompt encounters and let B scatter obliquely. Write the time and two spatial components in B's intervening rest frame. Set

$$
 Y=(1,0,0),\qquad P=(5/3,1,\sqrt7/3),\qquad Q=(13/5,12/5,0).
$$

Let $R$ reverse the spatial part of $Q$ and $S$ that of $P$. Take B's incoming and departing four-velocities to be $U=Q+Y-P$ and $V=R+Y-S$. All seven vectors are future unit timelike. For equal masses the two collisions at B conserve four-momentum by construction. At C an approaching resident with velocity $R$ exchanges with the probe of velocity $Q$. Give each of the four probe legs one proper unit. The displacement $Q+R$ joins B's two events at rest, and $P+Q+R+S$ joins A's at rest. The reader checks these identities exactly. This control fits the five encounters alone. It changes the scattering at B, keeping equal masses, free legs and prompt handling.

The nested observations rule out extending the complete-exchange explanation to both B turns with negligible displacement in handling. They do not establish inertial mass from work or measure gravitational acceleration.
