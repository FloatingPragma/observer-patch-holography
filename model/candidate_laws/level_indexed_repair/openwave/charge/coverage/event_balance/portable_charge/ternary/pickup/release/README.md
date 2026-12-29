# A one-door difference leaves worker 8 and appears at worker 5 · OW-01, OW-12

**On two complete Level 0 preparations, ordinary repair moves a measured difference with no extra net stock crossing the contact.** Before release, only worker 8 quotes a different first task between the two trials. Afterwards only worker 5 does. At the same credit in both trials, one grant lets 5 pay worker 0 in one trial and worker 8 in the other. A third placement leaves the difference at 8. A finite calculation shows why two equal additive responses cannot exhaust this particular difference. Its identification with electric charge remains open.

[Plan](PLAN.md) · [Raw receipts](receipts.json.gz) · [Native acquisition](acquire.py) · [Independent check](read.py) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=charge-coverage)

### Remove the timing programme (1, 2a, 2b)

Use the same three whole spheres and [compensated source preparations](../README.md) as the timed scan. At each of 0 and 8, prepare up to three paid issues and deposit directly at the neighbours that did not receive an issue. Call the numbers of issues $a,b$. Each trial starts clearance with the same six surplus units at the same workers. Changing $b$ from zero to one replaces one direct deposit at 5 by a payment from 8 to 5. Only 8’s first affordable door changes. Earlier histories can distinguish the two ways of preparing the funds.

Release all workers. No pilot, further grant, timing instruction or hold intervenes before clearance. Then, on separate matched copies, each of the 38 workers verifies it cannot pay unaided and buys its first task with one grant. Both ends record each working payment. All working stocks have returned to one. Reversing independent work order reproduces every release and price record. These are 48 preparations, 9,506 free payments and 1,824 first-task probes per work order.

**Full enrolled comparison.** On each placement ten of sixteen turn pairs have nonzero $b-a$ modulo three. Use the [remote calibration](../../README.md) on the paid doors, relative to the cleared $(0,0)$ comparison. Including every worker recovers the prepared value on all 48 trials. The following counts withhold the stated workers. The exterior sum alone does not in general recover the preparation.

| Collector home | Nonzero cases read correctly outside 0 and 8 | Also exclude all five first payees | Both source doors restored to the cleared reference |
|---|---:|---:|---:|
| 19 | 5/10 | 6/10 | 0/10 |
| 16 | 5/10 | 1/10 | 0/10 |
| 15 | 1/10 | 2/10 | 0/10 |

**Localized comparison found within the scan.** Hold $a$ at 1 or 2 and compare $b=0$ with $b=1$. The table applies to both choices. Each cell lists the two readings in that order. Clocks are local receipt counts at the probe. No claim depends on synchronizing workers or matching their earlier memories.

| Collector | 5’s credits | 5’s first payees | Only different ready door after clearance | Free payments 8 → 5 | Free payments 5 → 8 |
|---|---|---|---|---|---|
| 19 | 106, 106 | 0, 8 | 5 | 3, 2 | 4, 3 |
| 16 | 100, 100 | 0, 8 | 5 | 3, 2 | 4, 3 |
| 15 | 99, 100 | 8, 8 | 8 | 3, 3 | 3, 3 |

Every other directed count and each exit count agree within each pair. On 19 and 16 the second trial removes one payment each way. Thus an observer measuring only net stock flux would miss the effect. The price change is local even though several workers retain distinguishable histories.

The earlier timing substitution can also be rejected on the existing copies. Give each emitter one probe grant separately. Its recipient knows which emitter paid. Comparing the two recipient identities recovers $b-a$ through the measured cyclic door order, in all 108 preparations before and after the scan, including the six timing substitutes. All five possible recipients have the **same** stock weight, −1 modulo three. Address carries information that the sum of these two stock readings misses.

### What is indivisible?

Allow an additive stock-and-door meter with values in any abelian group. Let $q_u$ be its stock increment at physical register $u$, common to these three placements, with zero weight at the collector registers. A paid step $u\to v$ changes the door contribution at $u$ by $q_u-q_v$. On the measured [forty complete working turns](../../../README.md), the three increments at each site sum to zero. Take the formal sum of the stock units subject only to these relations and the six grounded registers.

At the initial cut the door at 8 advances from side 0 to 1, across its payment to 5. The difference is $g=q_8-q_5$. At clearance on 19 and 16 the door at 5 changes from side 0 to 2, the reverse of its last step to 8. Its difference is $-(q_5-q_8)=g$. This equality holds **for every such meter**. The remotely calibrated one gives $+1$ modulo three. That fact alone cannot exclude equal halves since $2+2=1$ modulo three.

**The class of $g$ has exact order 120 and is not twice any class.** Two short integer certificates suffice. Write $Lq$ for the vector with entries $3q_u-\sum_{v\sim u}q_v$. The list `COEFF` in [the checker](read.py) combines the paid relations to give

$$
0=\mathrm{COEFF}^T Lq
=120g+18q_{30}+42q_{31}-18q_{38}-42q_{39}.
$$

All four extra terms vanish by grounding. Conversely the list `WEIGHTS` satisfies every full-turn relation modulo 120, vanishes at all six grounded sites and sends $g$ to $0-119=1$ modulo 120. This proves the order and excludes $2x=g$ by parity. The certificate uses an integer combination of measured relations. There is no claim that an emitter physically cycles through 120 states.

This rules out two equal responses with no residual on this measured invariant. The same upper bound implies **every real additive charge factoring through these relations vanishes on this difference**, because $120q=0$ in the reals forces $q=0$. The result therefore gives no nonzero electron unit. The next comparison needs an independently calibrated electric response to these same two cuts. A nonzero response would have to see more than this portable grounded account. Equal electric readings would also have to imply equal measured parity before this particular obstruction could exclude two electrically equal daughters.

The same period bounds every stock-and-door difference under the six grounding conditions. An independently calibrated eighth of an electron turn would test half charges across this entire class. [Exact periods and physical premises](PERIODS.md)

### A different prediction on the Level 202 pair

On the [separate two-page preparation](../../../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/README.md), 32676884 and 32676894 each received once, leaving opposite residues. The [local calibration](../../../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/both_read.py#L145) gives every immediate payee of either reporter weight zero. Thus outgoing payments cannot change either local residue. After $r$ further receipts and $g$ direct grants at a reporter with weight $q$, it reads $q(1+r+g)$ modulo three. One further receipt at each with no direct grants reverses both signs. To clear both, each needs two more receipts modulo three before interrogation. This necessary condition uses that preparation’s own weights. The order-120 certificate applies only to the Level 0 comparison.

Run `python3 -IBS read.py` for the recorded checks and `python -IB acquire.py` in the reference environment for both native work orders.
