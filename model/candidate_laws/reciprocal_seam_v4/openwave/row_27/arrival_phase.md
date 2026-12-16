# A real first-hit record changes on the weighed pulse

**Holder 1544 first sees the tag at write two with probability 1/8 on every launch. The probability of first seeing it at write four changes with the source.** A second phase setting cancels that change exactly. Together the settings identify a hidden two-write delay and distinguish interference on a fixed schedule from a change in the time of sending.

[First-hit records](arrival_phase.json) · [Forward calculation](arrival_phase.py) · [All input columns and controls](test_arrival_phase.py)

## 2a · Who sends, who waits

Use the signed E,D source of the [two-source test](../row_26/pair_rim.md) with width 1/80, N=960 and either the original or six-sweep-later launch. Use one source at a time, with [E's independent energy comparison](../row_26/single_stop.md) on matched copies. Both paths serve even links then odd links, two continuing writes per sweep, zero internal flux and fixed exterior. These are simulated follow-ups on prepared paths. The numbers below name **path positions**, with the first tap at 1542. The launch label scale and the schedule matching the two local records are supplied.

At sweep 360, after 720 continuing writes, D1542 chooses colour 1 or 2 with equal probabilities and interchanges that colour with 3. The stock before sending contains only 1 and 2. The next turn faces D1543. After that turn leave 3 unchanged (+) or negate its amplitude at D1542 (−). A supplied aligned [port phase](port_pulse.md) repeated six times on the 3 ray implements the negation. Match the control slots, holding the guide between continuing writes. The [fair interchange](../row_26/fair_markers.md), isolated address and binary checks are apparatus.

D1544 checks for 3 after **each** of the next four writes from sweep 360. Stop at the first hit. A miss retains coherence between 1 and 2. Count all trials including no hit. There are no prescribed spatial delays or selected stop labels. Unlike a [sequence of terminal surveys](middle_guide.md), a hit at four requires an earlier miss on the same copy.

| Source | E moment | First at 2, either phase | First at 4 (+) | First at 4 (−) |
|---|---:|---:|---:|---:|
| Blank | 0 | .125 | .125 | 0 |
| Wide | 13.81219 | .125 | .12453729 | .00046271 |
| Later | 13.98485 | .125 | .12461849 | .00038151 |

The later launch increases the E moment by 81/80 while reducing the minus hit rate. An absolute error below .00004 on each minus rate separates those two predictions. No such shot precision is claimed.

## Why the phase sum removes the source

Number positions relative to the sender. On separate copies leave out the tag and hold the 0,1 link during the first turn, keeping the simultaneous −2,−1 and 2,3 turns. Let P be the sum of odd rates \((1-\langle S\rangle)/2\) for the three pairs among −1,1,2 at that stop. They can be read from local X,Y,Z sign products in the two-colour subspace since swap is \((I+XX+YY+ZZ)/2\).

Each active link has \(T=aI+bS,\ a=(1-i)/2,\ b=(1+i)/2\). The fair interchange writes 3 with probability 1/2. Averaged over the random choice its successful branch leaves the other sites in their initial marginal. The unique direct path then needs two swaps of squared amplitude 1/2 each. A miss at two leaves no way to hit at three because the receiver faces away.

To hit first at four the tag must either stay twice then move twice, or move, stay twice and move. Both have amplitude \(a^2b^2\). In the first path the spectators 1,2 interact at write two. In the second, the original colour at 1 has moved to 0 and interacts with −1. After identifying the final slots, the remaining map on the spectators is common to both paths. In particular the final move always exchanges the tag with a non-tag. Outside contacts at write two touch only spectators outside −1,1,2 and commute past these alternatives. Later spectator turns cancel in the squared norm. This is why six sites suffice even with an entangled exterior.

The two interfering maps are therefore \(T_{-1,1}\pm T_{1,2}\) up to common factors. The Hermitian part of \(T_{-1,1}^\dagger T_{1,2}\) is I/2 plus the sum of the two three-cycles divided by four. The alternating projector of three two-colour letters vanishes. Expanding it gives expectation \(1-P/2\) for that Hermitian part. Consequently
\[
 p_4^-=P/32,\qquad p_4^+=1/8-P/32.
\]
The [tests](test_arrival_phase.py) check these as operator identities on all 64 words and their coherences. Randomly forgetting the phase makes the fourth-write probability 1/16 on every input. The tagged comparison disturbs the source.

## Two loads that the four taps cannot distinguish

On fresh copies of the centred pulse multiply the occupied amplitude by
√ξ before normalizing. With b the original occupied squared norm before
normalization and blank probability C = 1/(1+ξb), choose ξb = 1/2 or 2.
The [four-tap comparison](../row_26/four_taps.md) uses two independent
guide pairs with a common fair launch sign σ. Each corrected E,D sign
pair i,j has probability (1+ijσμ)/4 given σ. Each single X mean vanishes
by the other guide's colour parity. Only the blank to occupied
interference contributes to μ, so μ scales with C√ξ. This is identical
for the two loads at every stop. Thus the full four-sign law agrees,
even before the material handoff.

The odd rates in P instead annihilate the blank and scale with Cξ.
The [independent replay](arrival_phase.py) gives

| ξb | Blank C | Weighted E mean | First at 4 (−) |
|---:|---:|---:|---:|
| 1/2 | 2/3 | 31.780017 | .001218864 |
| 2 | 1/3 | 63.560034 | .002437728 |

The weighted mean is Cξ times the unit amplitude energy moment in
the [pulse convention](../row_26/mark_limit.md). For this fixed shape
both it and the minus rate double. An absolute error below .00060 per
minus rate separates the two. The early probability and the sum of
late rates both stay at 1/8. This discriminates the loads with one
prompt phase setting. A separate blank count also distinguishes them.
Translating the shape relative to the detector need not preserve the
proportionality, as the six-sweep control shows.

## A held clock control

Independently delay the send and its phase operation by two writes on a fraction \(\alpha\) of copies. Keep the receiver's schedule fixed and hide that choice from the estimator. For delayed copies only the first front fits, with probability 1/8 at four. With \(u=p_2,\ l=p_4^++p_4^-\), the rates give
\[
 u=(1-\alpha)/8,\quad l=(1+\alpha)/8,\quad
 \alpha=(l-u)/(l+u).
\]
An unknown common retention factor cancels if every first hit still stops the experiment and dropped reports count as misses. All three inputs recover zero for prompt sends and .25 in the delayed control. With ideal retention, absolute error \(\epsilon\) per rate costs at most \(3\epsilon/(.25-3\epsilon)\) for \(3\epsilon<.25\).

Losing 40% of early reports alone fakes .25 on prompt trials. Check that case independently with the spectator measurement. Put \(x=P/4\) and \(c=p_4^-/l\). Then
\[
 \alpha=(c-x)/(1-c-x).
\]
The two-colour swap sum gives \(0\le P\le3/2\), hence \(1-c-x=(1-2x)/(1+\alpha)\ge1/8\). This second reading returns zero on the false delay. It needs the same late retention for both phases and an independent delay choice.

**2b · Scope.** The protocol detects a change in first-hit statistics with real local exchanges and no chart-based choice of receipt time. The phase sum rejects an apparent delay due to these material correlations. It identifies a delay fraction within the specified two-send model. Other latency changes, phase-dependent losses or changes of the traversal itself need separate controls. The continuing records do not calibrate proper seconds or show a change in a physical light cone. This leaves the connection between the [assigned chart](../row_26/one_site.md) and an independently measured distance open.
