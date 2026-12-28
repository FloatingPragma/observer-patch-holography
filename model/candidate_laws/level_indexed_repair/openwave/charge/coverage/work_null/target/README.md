# Can the returning target spend its signed work difference again? [OW-01]

**Yes.** After observer 32676887 had spent its original holding to refusal, two neighbours could send the work back. With one unchanged readout program the same observer then bought **0, 1 or 2 tasks** on the negative, reference and positive preparations. Admitting an extra incident payment raised all three readings by exactly one. Swapping the gate order preserved them. This remeasures the transported *work* difference on a single observer's clock. It also gives a direct test of whether this work could supply the electric charging measurement. [Plan](PLAN.md) · [Native books](books.json.gz) · [Readings](readings.json)

## 2a and 2b · Where and when was the reading made?

Use the [particle team's Level 202 relay](../../../../../experiments/particle_identification/joint/target_sign/transport/README.md). Its observer U = 32676887 first received payments from S = 32676884 and T = 32676880. At U's second receipt the transported ternary inventory and its work surplus or shortage were colocated. The experiment here begins **after** U spent those holdings. We reproduced the original relay and payout tickets and local prices on each copy. On the incident arm P = 32676882 paid U once between capture and that payout. On its control the corresponding grant was parked.

Give S and T two grants each so they each pay their two other contacts and face U. The four witnessed payments bypass U and preserve each donor's spendable balance. Enable an outlet by permitting it to pay U once. If it succeeds, buy its next two side tasks to restore its ready door. On refusal or a blank slot, park the same two grants away from the three observers. Try three slots per copy. U then pays ordinary tasks to its first refusal. A closing turn at P delivers a receipt to U in **every** arm, including when neither gate can pay. The local windows end at that identifiable receipt. P's other two payments go to different neighbours. The gates and their funding are supplied apparatus.

| Original preparation | Spare tasks at S, T after payout | U's tasks with S alone | With T alone | With S, S, T or T, S, S | Three-work contrast |
| --- | --- | ---: | ---: | ---: | ---: |
| Negative, parked | 0, 0 | 0 | 0 | **0** | 0 |
| Reference, parked | 0, 1 | 0 | 1 | **1** | −1 |
| Positive, parked | 1, 1 | 1 | 1 | **2** | −2 |
| Negative, incident | 1, 0 | 1 | 0 | **1** | −1 |
| Reference, incident | 1, 1 | 1 | 1 | **2** | −2 |
| Positive, incident | 2, 1 | 1 | 1 | **3** | −1 |

U can count the tasks itself. Its three-slot held reading is unchanged when both donors can pay and their order is reversed. On the parked reference, changing the enabled return from S to T changes the work at U from zero to one. The same switch on the probed negative changes it from one to zero. All 112 programs matched across physical collars five and nine, including 56 at each receiving priority. Each worker-to-worker payment appears in both books. [Reacquisition](acquire.py) · [Cold reader](read.py)

## Does this instrument measure positive reciprocal charging work?

Write $W(X)$ for the number of affordable tasks U actually pays after the specified gate program. $W(ST)=W(TS)=W(S)+W(T)$ throughout. The reporter can spend every accepted return. Of the eight funded single-outlet cases across the six rows, U's payment goes back to the donor that just paid it in **three**. In the other five it buys a task from a different neighbour. This tests where the work goes. Even a same-donor repayment leaves the gate apparatus's side payments in the books.

The last column is $W(SS)+W(TT)-2W(ST)$. Five negative values exclude the [positive quadratic charging-work implication](../README.md) for this instrument on these gate drives. A second attempt at a donor with only one spare task meets a real refusal. Source interchange gives equal mixed readings alongside this failure of positivity. The held three-slot readings establish a signed difference in affordable work once the common reference and incident grant are identified. Independent electric coupling, a common electron unit and isolatable charged products remain open.

**Could another calibration of the four task counts fix this?** Let $f(k)$ be the value assigned to $k$ affordable tasks, using the same scale on both incident settings. Every work function with an arbitrary constant, linear background and quadratic response on the two drives satisfies

$$
W(SST)=W(SS)+2W(ST)-2W(S)-W(T)+W(0).
$$

For the positive parked preparation, the observed counts on the left and the five on the right are respectively 2 and $(1,2,1,1,0)$. A calibrated work obeying this identity must have $f(2)=2f(1)-f(0)$. For the same positive source with the incident grant, the counts are 3 and $(2,2,1,1,0)$. They give $f(3)=3f(1)-2f(0)$. Thus the scale must be affine on the four measured values, even if the work coefficients differ between the two panels.

One last held control tries the **same** gate S three times. With the incident grant parked, U pays respectively **0, 1, 1, 1** tasks for zero, one, two or three attempts. With the grant incident it pays **0, 1, 2, 2**. A quadratic work has zero third finite difference along repeated identical drives. On the parked records that difference is $f(1)-3f(1)+3f(1)-f(0)=f(1)-f(0)$. The preceding equations now force **every common scalar calibration compatible with quadratic work to be constant on 0, 1, 2 and 3**. This holds even for reversed or nonmonotone scales and without positivity. A nontrivial quadratic electric-work calibration on these gate drives would have to use information beyond the number of tasks U can buy. [Lean implication](Calibration.lean)

Run `python3 -IBS read.py` here to verify the tables and replay card. Run `python3 -IB acquire.py` in the reference environment to reproduce both collars. [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=charge-coverage)
