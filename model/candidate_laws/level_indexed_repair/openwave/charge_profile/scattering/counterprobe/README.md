# Can two reversed drives identify electric charge?

On the same target at station 8, observer 5 measures a timing contrast of **−2¼, 0 and +2¼ credits** on three independently calibrated resident signs. The contrast changes sign when either source is reversed. Doubling the first source’s swing, however, makes the contrast **reverse**. Each incoming payment followed by an outward payment advances the target through one of three doors. Two advances have the same effect on its door as one backward advance. This explains all 45 timing settings, including the held measurements, at both intake priorities. [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=counterprobe)

## What the observers do

**2a · Observer measurements.** On the complete Level 0 sphere, prepare one resident at 8. Observer 5 reads its initial sign using the [independent three-pulse calibration](../README.md#one-receipt-reads-three-resident-signs). Station 7 then sends `2+u` real payments to 8 and station 25 sends `2+v`. Station 5 supplies two fixed payments. Each input prompts one ordinary outward payment from 8. Its holding returns to one. Each station retains its journal throughout its run.

Station 5 receives one payment in each of nine drive slots, using 16 as a pilot when 8 does not pay 5. A payment from 0 marks credit 24. Three subsequent payments from 25 to 8 fund the final readout. After six pilot credits at 5, let 8 pay once. Give 5 three more pilot credits before each of the two remaining opportunities. Observer 5 reads the interval $Y_s(u,v)$ from its mark to the one return from 8. The final train restores the post-drive holding and door. A separately funded assay checks the resident sign when 8 pays 5.

Take the difference under reversal of both source offsets, using the same clock throughout.

$$
H_s(d)=\frac{Y_s(d,1)-Y_s(d,-1)-Y_s(-d,1)+Y_s(-d,-1)}{4}.
$$

| Initial sign at 8 | Unit swing at 7 | If a bilinear response doubles | Measured double swing | Unit swing with one extra pilot |
|---|---:|---:|---:|---:|
| −1 | −9/4 | −9/2 | +9/4 | −5/2 |
| 0  | 0 | 0 | 0 | −1/4 |
| +1 | +9/4 | +9/2 | −9/4 | +11/4 |

For example, on the positive resident the four unit-swing returns come at credits **10, 7, 7, 13** after the mark. The double-swing returns come at **7, 13, 10, 7**. Adding one paid pilot between the first two return opportunities even makes the neutral resident give a nonzero contrast. The three-door prediction uses the actual input tickets, the initial sign and the pilot schedule. [Recorded readings](readings.json) · [Plan and held predictions](PLAN.md)

## What a second strength can establish

The reversal is independent of how the final return is scored. In **36 matched pairs**, adding three real inputs from 7 left the entire post-drive assay and both final readout books identical, including every participating observer’s final-window entries. Thus *any fixed numerical reader* of those final books obeys $H_s(2)=-H_s(1)$ at the measured corners. This finite result allows arbitrary nonlinear recalibration. An observer with access to the earlier input receipts can distinguish the differing budgets.

Suppose a proposed reading combines arbitrary separate one-source responses, an arbitrary joint response periodic every three tickets of the first source, and an additional term $c_s u v$. Then $c_s=(H_s(1)+H_s(2))/3$. The separate terms cancel in each contrast. For the periodic term, +2 agrees with −1 and −2 with +1, so its two contrasts cancel each other. Bounds $e_1,e_2$ on the observed contrasts give an error at most $(e_1+e_2)/3$ on the recovered coefficient. For receiver 5's latency the coefficient is exactly zero on both pilot schedules. Additional joint responses outside this model require independent controls. [Finite implication and error bound](Counterprobe.lean)

**2b · Shared records.** Observer 8 can count each pair in its own book for which a receipt from 7 precedes one from 25. On the positive resident the two contrasts of this count are **1 and 2**, giving coefficient **1**. Repeat the eight held corners with 25 paying first. The same coefficient moves to the opposite ordering while every final timed readout and resident assay agrees with the original. The count is an observable product of the numbers of incoming tickets. It supplies a positive sensitivity control. The timing contrast and the order comparison require only matched local receipts.

**OW-01 and OW-20.** This comparison tests a premise shared by both rows. Can observers identify a signed *electric* response independently of a three-valued inventory? A single drive strength would give all three sign reversals and a neutral null from ordinary clocked routing alone. A static work or recoil detector, independently identified source and electric standard, and a separation calibration for the Coulomb comparison remain open. [Independent force comparison](../../../../experiments/particle_identification/joint/counterforce/README.md)

Run `python3 -IBS read.py` for the cold receipt check and `python3 -IBS cards.py` for the replay. In the reference-law Python environment, `python3 -IB acquire.py` regenerates 90 two-source treatments and 16 additional order controls, with 196 clocked return windows across the two intake priorities. [Native books](books.json.gz)
