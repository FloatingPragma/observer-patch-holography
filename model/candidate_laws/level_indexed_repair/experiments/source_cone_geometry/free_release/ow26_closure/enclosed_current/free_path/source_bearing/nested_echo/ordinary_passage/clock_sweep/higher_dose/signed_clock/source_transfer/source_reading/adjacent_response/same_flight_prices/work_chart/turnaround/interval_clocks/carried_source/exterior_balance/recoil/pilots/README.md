# Can the first recoil fit the next receipt?

**2a and 2b · OW-26/27 · bounded Level 202, seed 1477.** On the [same purchases](../README.md) the first return can look like an isolated collision for several mass assignments. **One more receipt at 33 excludes two of them**, even allowing 16 to move arbitrarily after reunion. This tests the assignment of durations and motion to the records. No mass in this example is an estimate of the gravitational source.

Run `python3 -IBS read.py` here. The [reader](read.py) replays the earlier assay and all 20 probe histories. Numbers in brackets count local signed entries, including issues. The two clocks have separate origins. Compare the same directed tickets in issue and receipt order.

## Repeated readings before the purchase

All ten preparations leave the same prefixes at 16 and 33 through entries 172 and 108 respectively. The following earlier pairs are among 46 direct contacts.

| 16 issues and hears back | 33 receives and answers |
|---|---|
| 24 → 25 | 7 → 8 |
| 84 → 85 | 43 → 44 |
| 144 → 145 | 85 → 86 |

The three intervals at 16 close on the same three entries, receive from 29, send to 33, receive from 33. At 33 each closes on send to 52, receive from 16, send to 16. **Only two local repetitions of duration are needed**, one across each column. No clock ratio or vanishing wait is required.

Suppose these are direct light signals with negligible impulse between coasting observers in one flat local description, with $c=1$. In 16's rest frame let $r(t)=|\mathbf p+\mathbf v t|$ be the distance to 33 at reception. Equal proper waits at 33 give one wait $\delta$ in this frame. The elapsed time at 16 is

$$
r(t)+\delta+r(t+\delta).
$$

For nonzero relative velocity and nonzero miss distance this is strictly convex. It cannot take one value at three distinct times. On a line it decreases, is flat only for waits straddling the crossing, then increases. Three disjoint waits at one value are again impossible. Thus **the observers move together** under these hypotheses. A pair of equal echoes alone can straddle closest approach. Applying the result later needs continued motion together through the intervening contacts.

The timing rule matters. Assigning a positive duration by the last three entries **before** each gap fails for a comoving fit even on the earlier direct signals. The six contexts for 16[24→30] and [84→90] agree. Their arrivals must span equal times at 33. Yet 33[7→9] matches only the first two gaps of [43→47], leaving two positive gaps. Pricing by the three entries **ending** each gap passes the earlier comparison. This is a readout of completed intervals.

## A further receipt, with no fitted mass

Use the purchase at 7 in any of the ten preparations. The first reunion at 16[175] follows a dispatch at 16[174], impact at 33[109] and reply at 33[110]. Now keep the next issue to 33 and its receipt.

| Interval | Earlier comparison | After purchase |
|---|---|---|
| 33 issues and hears back | 86 → 87 | 110 → 111 |
| 16 receives and sends to 33 again | 145 → 150 | 175 → 180 |

At 33 the final **six** entries agree. At 16 the seven entries from the preceding issue through the next issue agree. This equality of words is measured. Let the earlier durations be $\tau,\sigma$ and the later ones $\tau',\sigma'$ respectively. Any positive price per closing triple at each reader implies $\tau'=\tau$ and $\sigma'=\sigma$. The following test needs just those two equalities. The earlier two direct light legs at rest give $2D=\tau-\sigma$ for range $D$.

**Prediction.** Suppose 16 launches at that same separation, both residents start comoving and the [isolated encounter conditions](../README.md#a-recoil-test-in-the-launchers-own-frame) hold. Let 33 coast after release until its next receipt. Then 16 **cannot** continue coasting through [180] with those two equalities. If it does coast, the later outer duration minus the inner duration must be strictly larger. This holds for any target mass, any launch recoil and any target storage time.

### Proof and quantitative alternatives

Use the launcher's frame $W$ after launch. Write $d$ for the separation **at dispatch** in the prior common rest frame $A$. The probe has unit mass, four-velocity $P$, and rapidity $\eta$ relative to $W$. Conservation at launch gives $P\cdot W\ge P\cdot A$ by the earlier recoil proof. Thus the outward displacement in $W$ is at least $d$ (same flight proper time, greater or equal rapidity). With $\hat p$ along its spatial momentum, $\hat p\cdot\mathbf A\ge A^0-1$ follows from the same inequality.

The target of mass $H$ coasts during storage with momentum $C=P+HA$. At release its position is $x\mathbf n$, a positive multiple of $\mathbf P$ plus a nonnegative multiple of $\mathbf C$. Hence $x\ge d$ and $\mathbf n\cdot\mathbf C\ge\hat p\cdot\mathbf C$. The returning unit $Q$ heads along $-\mathbf n$ at rapidity $b>0$. Put $q=e^b$. Write $R$ for the remnant four-velocity, $M\ge H$ for its mass and $\chi=R^0-\mathbf n\cdot\mathbf R$. Taking the component $t-\mathbf n\cdot\mathbf x$ of momentum conservation gives

$$
M\chi \le H+e^{-\eta}-q,\qquad 0<\chi<1-(q-1)/H.
$$

That same component of displacement cannot decrease along a future causal path. From release at 33 to reunion at 16 it increases by $x(1+\coth b)$. From reunion until the new issue at 16 it increases by $J=\Delta t_{16}-\mathbf n\cdot\Delta\mathbf x_{16}>0$ in $W$. The last signal must still reach 33. Consequently

$$
\chi\tau'\ \ge\ x(1+\coth b)+J\ \ge\ 2d\,q^2/(q^2-1)+J .
$$

* With continued coasting $J=\sigma'$, so $\tau'-\sigma'>2d$. If $d=D$ the repeated durations fail.
* Allow arbitrary later motion of 16. For $d=D$ and repeated durations, $J<\sigma'$. This requires motion with a component towards the position where 33 sent the reply. If $L=\chi\tau'-x(1+\coth b)>0$ is below $\sigma'$, some speed in $W$ must reach at least $(1-(L/\sigma')^2)/(1+(L/\sigma')^2)$ by integrating the minimum of $\gamma(1-v)$ along 16's path.
* Even ignoring $J$, for $a=1-2d/\tau'$ one needs $a q^2>1$ and
$$
H>\frac{(q-1)^2(q+1)}{a q^2-1}.
$$
The minimum occurs at the single root of $a(q^3+q^2+2q)-3q-1=0$ above $1/\sqrt a$ since the polynomial starts negative there and is increasing. For the illustrative $d=12,\tau'=45$ the replay bounds the minimum above **3.4305** by rational bisection.
* An inward shift before release matters. A launcher can store the incoming unit as a moving compound and separate with the original momenta nearer the target. With a measured shift bound $\Delta$ replace $d$ by $\max(0,D-\Delta)$. Likewise extra delays on the earlier light legs would reduce the inferred $D$. The signatures alone do not exclude either change.

## Controls on the actual words

A table found by linear feasibility search gives positive closing prices at both readers. It assigns all 46 prior direct legs duration 12 and respects the 274 latest cross-observer causal bounds from all 7,794 earlier entries, including indirect dependencies. Only the two readers are dated. The first new receipt at either launcher is more than 12 units after the other reader’s last earlier entry in this chart. The earlier outer and inner intervals are 45 and 21. These numbers were chosen with the later comparison in view. They are **examples**, without independent calibration.

Take each launch as a unit passing through the launcher without changing its velocity, at speed $4/5$. Treat the preceding receipt as preparation, with the collision at dispatch, one local duration unit after preparation. For compound rapidity $\log w$, elastic separation in one dimension gives remnant rapidity $2\log w$ and reply rapidity $\log(w^2/3)$. The replay checks energy, momentum, storage and reunion exactly. Both residents have the same mass $H$ within each example. Each example uses one price table across both buyers. They differ only on two closing triples at 16 absent from the earlier history.

| $w$ | $H$ | 52 purchase, round trip at 33 | 7 purchase, round trip at 16 | Further receipt 33[111] on 7 |
|---|---|---|---|---|
| 3/2 | 9/5 | 81 | 81 | Too early even for immediate news |
| 4/3 | 65/21 | 81 | 25935/473 | Too early even for immediate news |
| 51/50 | 6633/101 | 81 | 217237383/5498311 | Causally possible with a supplied boost |

In the last control, after reunion let 16 move towards 33 at $5/13$ for its 21 proper units. The final link is then timelike. This checks a kinematic escape only. It supplies that impulse and leaves the dynamics of the intervening contacts untested.

The comparison distinguishes three readings to seek independently, the early light range carried to launch, the two repeated durations and motion after reunion. It requires evidence for which payments can time light and which can track a freely moving massive unit. The resident tested here is at **33**, distinct from the deposit priced by 27 at **12**. No inverse-square acceleration, gravitational strength, bending or gravitational clock shift has been inferred.
