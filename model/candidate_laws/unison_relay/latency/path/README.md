# A return within a single record at home 17

**On an ordinary settled sphere, home 17 records a departure, a
return and another departure in one active write.** Changing a
single input at home 13 keeps the first departure and removes the
return. The electric meter at 17 changes by one on the last
contact. Between the very same two contacts, the earlier electric
pulse test is silent in both directions through write 25.

If each transfer happens at the contact within that local period,
the path supplies an upper bound on travel time. Four separate
electric measurements supply a lower bound under a model of
additive delays. Together they give **between half and one period**
for contacts 24 and 12. Without the timing and detector assumptions
the observations establish the ordered transfers and the response
to the change of input.

[Record search](circuit.py) · [Path and measurements](circuit.json) ·
[Controlled test](PLAN.md) · [Two arms](read.json) · [Bounds](bounds.json) ·
[Lean implications](Circuit.lean) · [Checks](test_path.py)

## 1 · Which load made the trip?

This is a retrospective search across four sets of 96 complete L0
[Relay](../../law.py) settlements. All have random openings and
ordinary offers. The reader checks the records and the twenty
observer seals of each settlement. There are 1,430 active writes,
43 starts with zero writes and 80 with one. These are the
[first](../../strings/random_receipts.json),
[second](../../strings/validation_receipts.json),
[third](../../elapsed/ordinary_receipts.json) and
[fourth](../../elapsed/circle_receipts.json) sets.

For each consecutive pair of closes, track a double if there is
exactly one double at both ends. Apply the same rule independently
to vacancies. This gives 942 intervals with 828 changes of closing
address. A balanced contact cannot create a double when neither
load is double. A single meeting a double keeps one double. A
vacancy meeting it removes it. Thus the moving double in any
selected interval is unique throughout. Interchanging zero and
two gives the vacancy argument.

The reader follows a departing load into the receiving home at the
matching reciprocal slot, then reads the next slot there. It uses
no ordering between unrelated comparisons. Exactly one of the
selected intervals includes a departure from its starting home and
a return there before the next close. On **202612297**, close 38 at
17 reports a double. At write 39 that home reads **68, 52, 68**
on encounters with 8, 12 and 7. Code 68 sends the double to a
single. Its reciprocal code is 52. The other homes' matching
records establish the path.

| From | To | Sending slot | Receiving slot | Seam |
|---:|---:|---:|---:|---:|
| 17 | 8 | 1 | 1 | 25 |
| 8 | 18 | 2 | 1 | 23 |
| 18 | 13 | 2 | 1 | 24 |
| 13 | 12 | 2 | 2 | 15 |
| 12 | 17 | 3 | 2 | 11 |
| 17 | 7 | 3 | 3 | 12 |

The [hand trace](../../elapsed/FLOW.md) independently follows the
initial hand from 8. It accompanies the double through every transfer
in the table. Its first detector sign is positive at home 3 on
write 41, when the sphere settles. The intermediate signs of the
departed homes concern other hands. This tracks a finite disturbance
until the read. Neither its mass nor stable free motion follows.

## 2a · Could a change at 13 affect what 17 reads?

The [follow-up plan](PLAN.md) fixed the intervention and the local
prediction before replay. The [driver](runs.py) executes both arms
from the opening through settlement, comparing the opposite legal
service order and delivery at all twenty homes. [Receipts](receipts.json)
and [tapes](arms.npz) include every active write. Arm A duplicates
the selected archive, including the full history digest. Arm B
changes only the opening error of 13 on seam 24 at write 39.
The offers at 13 and 18 were −0.63619 and −3.14204. Lowering the
first by $2\sqrt6$ changes which home keeps the extra unit.

| Arm | Home 17 local triple | Electric close on seam 12 | Double after write 39 | Settlement |
|---|---|---:|---:|---:|
| A | 68, 52, 68 | 0.4568033 | 7 | 41 |
| B | 68, 40, 40 | −0.5431967 | 19 | 40 |

The [decision](read.py) uses just the final code at 17. The entire
prefix through close 38 agrees. The appointments and other offers
on 39 agree. In B the double reaches 18 as before, stays there
during the contact with 13, then moves to 9 and 19. A pair of
singles gives code 40 at the last two slots of 17. The loop
meters agree on this write. Every change of the electric close
equals the local gain difference within $10^{-12}$.

This comparison uses the same input noise in two preparations.
It establishes the influence on this record. The choice at 13
was supplied at opening of the write. Home 17 has no timestamp
for that choice. Code changes do not time the experimenter's action.

## 2b · Which travel times agree with the readings?

The twenty homes agree on the delivered records on each sphere.
Use one active origin reference interval $\pi/(6\ln3)$ as one
period. The containment hypothesis is that all three contacts
recorded at 17 on write 39 take place between its closes 38 and
39, with the matched transfers ordered along the chain. The two
closes supply the endpoints. The journal supplies no measured
fractional times for the slots.

Assume the contacts in the table and the same contacts in the
[controlled electric sweep](../../radar/OPTICAL.md) have common
travel distances. Let $D$ be a reciprocal minimum travel time in
these units with the triangle inequality. The six transfers
then require

$$
 D(25,23)+D(23,24)+D(24,15)+D(15,11)+D(11,12)\le1 .
$$

In particular $D(24,12)<1$ if the first two links cost positive
time. The argument uses a single local clock for the moving load.
It requires no synchronized home clocks or shared positions of
the **homes** between ordinary starts. The identification of
**seams** across preparations remains an assumption.

### A lower bound despite the missing direct electric reading

Use the existing paired pulse sweeps, which suppress further
transfers through write 25. Measure the first visible half-difference
from close one. Thresholds $10^{-10}$, $10^{-8}$ and $10^{-6}$
give the same lags. The direct pair 24 and 12 shows no onset
in either direction. That silence supplies no lower bound. Instead,
compare the same two listeners across launches.

| Launch | Sweep arms | Lag at 20 | Lag at 28 |
|---:|---|---:|---:|
| 12 | 20, 21 | 2 | 3 |
| 24 | 40, 41 | 3 | 1 |

Assume the visible bin $k$ contains the fastest travel plus an
arbitrary fixed launch bias $u_i$ and listener bias $v_j$, so
$k-1 < D(i,j)+u_i+v_j\le k$. Fixed clock offsets enter these
biases. Add the two lower bounds off the diagonal and subtract
the two upper bounds on the diagonal. The biases cancel.

$$
 1 < D(12,28)-D(24,28)+D(24,20)-D(12,20)
 \le 2D(24,12).
$$

Thus $1/2<D(24,12)<1$. No angular assignment enters. The argument
is related to the [four-contact delay comparison](../range/README.md).
A delay that depends jointly on the source and listener, or a wait
on the way, can change this implication.

**Why the interval cannot be tightened on these data alone.** The
[integer checks](bounds.py) cover the five ordered legs, every
triangle on 30 seams and all 600 visible distinct-contact bins.
The [fitted controls](controls.json) use a nonnegative delay at
each seam for either role. They allow arbitrary finite metrics.
The interior example has $D(24,12)=56/80$ and the legs take
8, 10, 10, 36 and 12 eightieths of a period. The other two
examples reach $1/2$ and 1 under **relaxed** inequalities allowing
coincident points and closed lower bin edges. Interpolate each
with any positive weight on the interior example. Every required
strict inequality then holds, because the distance and bias
constraints are linear. This realizes every interior value.
These fits say nothing about dimension, the silent pairs, other
carrier trips or unknown delays in the waveforms. They are
controls on just the stated bounds.

### What a common delay would require

From reference seam 7, the reciprocal comparisons with 24 both
give lag one, and those with 12 give lag three. Offsets cancel in
each reciprocal average. For an excess far delay $\delta$ this
requires $D(7,12)-D(7,24)>1-\delta$. The left side is bounded by
$D(24,12)<1$, so the two delays must differ. This conclusion
requires neither isotropy nor a choice of angular chart.

With a **further** isotropic nondecreasing distance law and each
contact at its [measured edge midpoint](../../watch/PATCH.md),
the five successive separations are all 36°. The 7 to 12 angle
is 144° and 7 to 24 is 60°. The same angles occur in the earlier
reciprocal calibration. Each of the five separations covers at
least a third of the difference of the two radar angles. This
remains true within 2° of each assigned direction, even with
$10^{-12}$ uncertainty per chart entry. By the triangle inequality
along a great circle each leg therefore costs more than
$(1-\delta)/3$. Together they require **$\delta>2/5$** or, if
the delays are equal, more than **5/3 periods** in the window.
The [arithmetic proof](Circuit.lean) states each conditional bound.

**Localization control.** If a crossing can occur anywhere on a
shared side independently of where the electric pulse is read,
the first five contacts can all be near corner 6 and the last
near corner 2. These corners are 63.435° apart. Even allowing
0.5° around each chosen corner along its edge keeps the total
below 70°. A surface speed of 70° per period with prompt midpoint
pulses reproduces the visible bins and allows those crossings in
one period. This drops the common contact location hypothesis.

### A return using closes alone

There are 71 two-write returns to the starting home with a
different intermediate home under the same uniqueness test.
Only one has centre separation above 90°. In **202612280** the
sole double moves from 5 at close 8 to 13 at 9 and back at 10
via 19 and 14 in opposite orders. The initial hand from 3 is
first read at 11 on write 13 with a negative sign. Put the
closing positions within 10° of the two face centres, 109.471°
apart. Each leg exceeds the radar angular difference even with
2° uncertainty in the radar locations. Thus both legs require
more than two periods in all under equal delay and the isotropic
law. Only the clock at 5 enters. With free placement within
the home patches, one may instead use corners 9 and 8, 63.435°
apart, which fit at 70° per period. The close-only test needs
a better localization than membership in a home patch.

The unresolved comparison is an independent bound on where and
when a service inside a local record becomes a physical crossing.
A travelling hand with a calibrated reading **between** two
contacts could test that interpretation. No gravity or particle
identification follows from these bounds alone.

## Reproduction

From the repository root the first command repeats acquisition
in a disposable checkout. The remaining commands use the saved
records. The optional [fit search](fit.py) only finds examples.
The integer verifier accepts the witnesses without optimization.

~~~sh
p=model.candidate_laws.unison_relay.latency.path
python -B -m "$p.runs" ../large-defect-collider
python -B -m "$p.read"
python -B -m "$p.circuit"
python -B -m "$p.bounds"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/path
(cd Lean && lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/latency/path/Circuit.lean)
~~~
