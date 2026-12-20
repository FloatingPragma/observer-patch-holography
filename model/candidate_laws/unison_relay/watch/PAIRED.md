# Both hands remember a detour taken by one

Home 11 sent its double to 16 and got it back one write later.
The vacancy took exactly the same path in both preparations.
At their meeting, **both detector phases changed**. Paired electric
readings predict a change of $-0.19986$ radians at 5 and $-0.02881$
at 15. The shift at 15 survives even though the vacancy hand never
visited the changed contact. A second comparison isolates the
opposite phases produced by a stored electric gradient.

[Plan](DETOUR_PLAN.md) · [Settlements](detour_runs.py) ·
[Receipts](detour_receipts.json) · [Reader](paired.py) ·
[Intervals](paired.json) · [Tests](test_paired.py)

## 1 · Which hands reach the detectors?

On each complete L0 Relay history the broadcast words and visit
orders identify two [uninterrupted hands](PHASE.md). Follow each
through the signed link whenever a contact transfers a unit,
including the compulsory final exchange. Count each origin's active
writes at reference interval $\pi/(6\ln 3)$.

| Hand | Extra moves on the detour | Common last moves | Detector at write 9 |
|---|---|---|---|
| Double from 11 | 11 to 16 on 2, back on 3 | 11 to 10 on 7, to 15 on 8, to 5 on 9 | 5 |
| Vacancy from 1 | None | 1 to 5 on 7, to 15 on 9 | 15 |

All 504 settlements give these paths. Neither traveling hand is
read before the meeting. The two routes use the same first deposit
$q w$ with $q=-1,0,1$ on the [six-edge cut](../belt/PLAN.md).
A separate comparison at each $q$ changes the initial relative
phase of one hand by $j\pi/2$. Each scan bisects both detector
uniforms in 12 complete settlements, using the signs produced by
the law. The unshifted preparation is shared. Changing one initial
phase leaves the other detector bracket unchanged. All contacts
use full port turns. These repetitions give controlled probability
intervals of width $2^{-12}$.

## 2a · Recover the signed phases separately

For each detector and route, use the six probabilities at $j=0,1$
across the three polarities. Write $F_q=P_q(0)-iP_q(1)$, using
quarter-turn indices. Under the [common visibility assumption](PHASE.md)
the multiplier for positive $q$ is

$$
 u=-\frac{F_+-F_0}{F_- - F_0}.
$$

No frequency, hand path or phase of the other detector enters this
estimate. The only possible integer $M$ in $[-8,8]$ satisfying
$u=\exp(-5iM/18)$ within each interval agrees with the value from
the [weighted contact count](phase_math.py). Angles are principal
values in radians with limits rounded outwards.

| Route | At 5 | At 15 | $M_D,M_V$ |
|---|---:|---:|---:|
| Direct | [−2.22377, −2.22107] | [2.22061, 2.22378] | 8, −8 |
| Detour | [−2.22379, −2.22104] | [2.22027, 2.22343] | 8, −8 |

All 24 reserved brackets at $j=2,3$ overlap the predictions from
the first two settings. Reusing all four settings gives a further
check. Define

$$
 Z_q=P_q(0)-P_q(2)+i[P_q(3)-P_q(1)].
$$

Both $Z_+/Z_0$ and $Z_-/Z_0$ agree with the respective multipliers
$u$ and $u^{-1}$. Opposite signs follow for these paths because
both hands cross the cut only at the last meeting and in opposite
directions. Both routes stay on the original sides until then.

## 2b · Why the last transfer matters

The contact current weighted by the number of preceding writes is
$J=-8$. Contact 21 alone contributes $C=-8$. It carries one unit,
but both hands cross. Thus $M_V-M_D=J+C=-16$. The observed phase
of $u_V/u_D$ lies between $-1.844$ and $-1.833$ radians on each
route. It includes $40/9-2\pi$. Counting the last crossing just
once would give $20/9$, outside both intervals. Removing the last
crossing from the meter comparison would predict zero for both
hands. These are load and phase calibrations. The experiment does
not identify the electromagnetic charge of a particle.

## Predict the change of route from different instruments

This additional test is retrospective. Fix $q$. Subtract the direct
arm from the detour. Use the 30 electric closes $p_k$ and, separately,
the opening averages $m_k$ of the two meters on each contact. The
laboratory supplies common additive errors between routes, including
the same priority settings. Under the [central drift](../../unison_loom/connection.py)
the link angle difference at the opening of write $k$ is

$$
 \Delta\theta_{k,e}=\frac13\sum_{r=1}^{k-1}\Delta p_{r,e}
 =\frac13\sum_{r=2}^{k}\Delta m_{r,e}.
$$

The shifts of the paired meters agree write by write within
$10^{-10}$. Put $d_{k,e}=+1$ for a hand crossing from low to high,
$-1$ backwards and zero otherwise, taking the detour history.
The proposed change of relative phase is

$$
 \gamma=-\frac56\sum_{k,e} d_{k,e}\Delta\theta_{k,e}.
$$

The only extra crossings are on edge 10 at 2 and 3. In the direct
arm the electric gradient vanishes on 10 and there has been no
other current yet. Its link angle there is zero. This is why the
difference above needs no term for a nonzero reference link on the
extra crossings. The free turn count, terminal basis and all full
port turns are unchanged. The prediction assumes this calibration
of the hand on the two routes.

| Hand | Paired meter prediction for $\gamma$ | Neutral detector comparison | All three polarities agree |
|---|---:|---:|---|
| Double | −0.19986046 | [−0.20108, −0.19850] | Yes |
| Vacancy | −0.02880728 | [−0.02995, −0.02758] | Yes |

Here the detector comparison is the argument of the detour
$Z_q$ divided by the direct $Z_q$. Keeping only the immediate
return on 10 gives $-5/18$ at 5 and zero at 15. Both miss.
In particular, identical paths of the vacancy need not have
identical electric readings on the links they traverse.

One can predict the **probabilities** using only the direct detector
scan and the paired meters. Let $c$ be the direct half-sum of opposite
preparations. Then

$$
 P_q^{\rm detour}(j)=c+\tfrac12\operatorname{Re}
 \left(i^j Z_q^{\rm direct}\exp(i\gamma)\right).
$$

Allow $10^{-10}$ radians for the numerical phase calculation.
All 24 predictions overlap the measured detour intervals.
Keeping the direct reading unchanged misses 23 of 24. The one
unresolved comparison is at 15 with negative $q$ and $j=1$.
This check reuses the scans. The paired electric differences would
be unavailable to an observer in one ordinary run.

## What survives averaging over polarity?

A detector can change substantially under an odd phase even after
averaging the two signs of the source. With
$\delta=-5M/18$, the probability difference is

$$
 E_j=\tfrac12[P_+(j)+P_-(j)]-P_0(j)
 =(\cos\delta-1)\frac{P_0(j)-P_0(j+2)}2
$$

with indices taken modulo four. For the hand from 11 after the
detour, $E_0$ lies in $[0.58251,0.58301]$. All 16 raw differences
exclude zero. Subtracting the right-hand prediction leaves all
16 intervals compatible with zero and inside $\pm0.000565$.
The corresponding differences of the [opposed clock readings](Rate.lean),
$5(E_j+E_{j+2})$, all contain zero and lie within $\pm0.003052$.
The calculation uses 128-bit interval arithmetic on the detector
brackets. A polarity-even probability alone supplies no evidence
of a clock delay. These comparisons leave the conversion to proper
duration open.
