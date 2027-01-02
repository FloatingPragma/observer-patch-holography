# Can one work unit be one inertial mass?

**2a and 2b · OW-26 · bounded Level 202 · [source preparation](../../PLAN.md).** Observer 27 can price a deposit at 12. On that same branch, 5 sends to 12 and hears back. Suppose an observer interprets these entries as isolated collisions of massive bodies. If the two residents initially move together, **the target must be heavier than the travelling unit**. The inference allows a recoiling launcher and time spent handling the reply. It needs no measurement of a reversal angle. The records do not yet establish initial comotion or that collision interpretation.

## What the observers actually have

On the [closed balance](../README.md), 27 counts 2, 3, 2 turns when the first arrival at 12 is retained, parked or replaced. The two reference prices are 3 before and after. The target starts with four minus its price in work units. On the parked branch this is **one**. No other payment intervenes there before the probe. The two trials from 7 and 52 give respectively $14\to5\to12\to5$ and $0\to5\to12\to5$. The visit to 12 occurs at transfer 27 or 22 and is unique. Its work balance goes from one to two and back to one. The receipt back at 5 immediately follows its dispatch in its own book. Retain or replace the surplus and the first passage becomes $25\to12\to27$ after the continued source journey. This also changes the history of the apparatus.

There is a second comparison before either of two residents has any contact with this probe. On all ten branches a purchase at 7 gives $7\to16\to33\to16$ (after an initial trip to 0 and back on the parked branch at 12). A purchase at 52 gives $52\to33\to16\to33$. Neither 16 nor 33 has a payment in the source journey or in the balance readings. That silence does not establish that the residents are comoving. In contrast, 5 has had earlier contacts.

[Replay](read.py) with `python3 -IBS read.py`. It checks the [original](../../books.json.gz) and [instrumented](../books.json.gz) records through all 49 balance cycles and 20 probe records. The physical inference below is conditional on the specified effective dynamics.

## A recoil test in the launcher's own frame

Fit the three encounters in a common inertial patch with $c=1$ and signature $+---$. Use the travelling mass as the unit. At the first encounter let a unit arrive and a unit leave. The launcher's invariant mass $L>0$ is unchanged. At the second encounter the target of mass $H>0$ receives the unit and sends a unit back. Its final invariant mass is at least $H$. Allow any storage duration during which the compound coasts with the total momentum. No external support, extra momentum carrier or released internal energy is permitted. Require distinct encounters, a nonzero outward distance and straight free legs. Identify the last receipt with reunion with the same coasting launcher.

Let $A,B$ be the initial four-velocities of the launcher and target, $W$ the launcher's after launch, and $P,Q$ those of the outward and returning unit. All five have norm one. Squaring the incoming and remnant momenta gives

$$
  [P+L(W-A)]^2=1,\qquad [P+HB-Q]^2\ge H^2,
$$
$$
  P\cdot W=P\cdot A+L(A\cdot W-1)\ge P\cdot A,\qquad
  P\cdot Q-1\le H(P\cdot B-Q\cdot B)\le H(P\cdot B-1).
$$

Let $R$ be the unit direction of the displacement from first impact on the target to reunion, including storage. This displacement is a positive multiple of $Q$ plus a nonnegative multiple of $P+HB$. In the rest frame of $P$, the compound moves no faster than $B$ and the chord velocity is a time-weighted average of the compound and reply velocities. Hence

$$
 P\cdot R-1\le\max(1,H)(P\cdot B-1).
$$

Write $\eta,\beta,s$ for the relative rapidities of $(P,W),(R,W),(A,B)$. In the frame of $W$ the outward displacement and the chord are opposite, so $P\cdot R=\cosh(\eta+\beta)$. The rapidity triangle inequality and the first collision give $P\cdot B\le\cosh(\eta+s)$. If $\beta>s$ then

$$
 H\ge\left[\frac{\sinh((\eta+\beta)/2)}{\sinh((\eta+s)/2)}\right]^2 > e^{\beta-s}.
$$

The last inequality follows by expanding both hyperbolic sines. In particular a target no heavier than the probe requires $s\ge\beta$.

## Two finite measurements would suffice

In the coasting launcher's frame let $d$ be the distance to first impact, $T$ the launcher's own elapsed time until reunion and $D=d/(cT)$. The outward leg takes more than fraction $D$ of the interval. Thus $0<D<1/2$ and $\tanh\beta>D/(1-D)$. Given a lower bound $D_{\min}>0$ and an upper bound $s_{\max}$, put

$$
 K=\frac{e^{-s_{\max}}}{\sqrt{1-2D_{\min}}}.
$$

If $K\ge1$, then $H>K$. Even an arbitrarily small positive distance suffices at exact initial comotion. For example $D_{\min}=0.1$ and initial relative speed at most $0.05c$ give $K=\sqrt{95/84}>1.063$. These numbers illustrate the test.

**Control.** Equal masses do work if the target is already approaching. In one dimension exchange velocities at both collisions. A moving input leaves the launcher at rest and travels to the approaching target. The latter's incoming velocity becomes the reply velocity and brings it back. An arbitrarily small closing speed works given enough time. A mounted relay can also exchange momentum with its support.

This comparison removes the need to hold the launcher fixed after dispatch, to subtract storage time or to assign an angle to a door. To use it physically, establish the isolated encounters and bound $D$ and $s$ on these histories. A work price alone provides neither. Even a successful mass bound would still require a check of free acceleration across radii and an independent prediction of its strength.
