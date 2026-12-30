# Apply the same turn before and after one paid crossing

On the 1940 optical preparation, the same moving surplus pays from P (33363969) to Y (33360896) on its ninth contact and then funds Y’s next job. An independently calibrated signed outlet meter reads **−1 at P and −3 at Y**. Its conservation law leaves +2 at P’s advanced door. The native records establish both readings and that door change. A locally replenished surplus reproduces the flight, and a vacant release gives no flight. The 2,466 settings used for each signed measurement are paid configurations of the detector. They establish no coherent phase by themselves. [Direct measurements and controls](../README.md) · [Independent check](read.py)

**A held comparison.** Let $A_P,A_Y$ be the sharp, unit-modulus responses to the same independently calibrated reversible command on the surplus, relative to idle references. Compare an arm that applies the command just before the P→Y transfer with an arm that applies it just afterwards. The same transport must preserve the compared component and its relative phase. Match terminal matter and guide settings, use matched sham operations on the idle sites, and bound any drive-induced guide or door phase, leakage, which-arm information and loss of coherence. Obtain calibrated visibility on the transported component. A two-quadrature reading at Y sets $A_Y=+i$ or $-i$. This specifies a quarter-turn phase without specifying how many complete turns occurred.

Consider two interpretations of this intervention.

- **Portable response.** The travelling unit keeps its sharp response under this transfer, so $A_P=A_Y$.
- **Response proportional to the signed outlet value.** If the sharp product charge couples to the common command in the ratio −1 to −3, then $A_P^3=A_Y$. Treating an average over outlet settings as a sharp individual phase is a premise of this interpretation.

The relative phase is $C=A_P/A_Y$. The portable response gives $C=1$. The second gives $C^3=A_Y^{-2}=-1$, hence $C=-1$ or $e^{\pm i\pi/3}$. A balanced, aligned bright output of unit visibility therefore reads **1 versus at most 3/4**. With three identical commands before the transfer on one arm and three after on the other, the comparison reads $C^3$. It gives **1 versus 0** on the bright output, independently of the cube-root branch. This repeated test needs phase composition across all three commands, identical return of the compared component and a common background calibration.

### What the command setting buys

Write $A_Y=e^{i\theta}$. Under the cubic hypothesis the nearest possible $C$ to unity is at angular distance $\operatorname{dist}(2\theta,2\pi\mathbb Z)/3$. A quarter turn maximizes this worst-case distance at $\pi/3$. A reference phase of $+1$ or $-1$ permits $C=1$ in both accounts when the unwrapped drive is unknown. An independently unwrapped half or full turn would instead give relative phase $e^{\mp2\pi i/3}$ or its conjugate under proportional coupling, with ideal bright fraction 1/4. Three repeated commands are minimal for eliminating all cubic branches by repetition because their relative phases are spaced by $2\pi/3$.

If a qualified physical response lies in a cyclic phase channel of order 368, cubing is invertible and the only root at a Y quarter turn is $A_P=A_Y^{-1}$. One comparison then already gives the dark port under proportional coupling. A channel of order 144 allows all three roots. These conclusions require membership of the *product response* in that common channel. A repeating detector page alone supplies no such membership.

### Gain, visibility and a falsifying control

A constant-charge product given just one third of the intended drive at P can have $A_P=e^{i\pi/6}$ while $A_Y=i$. It reproduces all cubic predictions, including the three-command dark port. Transfer a separate, sharply responding standard through both locations with identical phase frames and the same support and dose. Test the drive on each arm and in both orders, its inverse, three successive commands, an empty route and the emptied/restocked guide. A fractional voltage-calibration uncertainty by itself gives no bound on phase error at arbitrary unwrapped drive. A direct bound on the relative phase or an independent bound on the total excursion is needed.

Here is one resolution budget in degrees, supplied for instrument design. Write $d$ for shortest circular distance. Allow 5° on the Y quarter-turn, 3° in $d(C,1)$ for the portable account, and 9° in $d(A_P^3,A_Y)$ for the proportional account. Allow a further 2° of reference error for one command or 4° including composition error for three. With calibrated visibility between 0.90 and 0.98, and combined additive readout and statistical uncertainty at most 0.01 per bright fraction, the predictions remain separated.

| Exposure | Portable bright fraction, lower bound | Proportional bright fraction, upper bound |
| --- | ---: | ---: |
| One compared with one | 0.938 | 0.814 |
| Three compared with three | 0.928 | 0.096 |

For a Y error $\delta$ and a cubic error $s$, the phase of $C^3$ stays within $2\delta+s$ of $\pi$. Thus the one-command $C$ lies at least $(\pi-2\delta-s)/3$ from zero when the numerator is positive. A portable comparison after three commands has at most three times its single-command phase error before composition and reference error are added. The [reader](read.py) propagates these bounds through $(1+V\cos\phi)/2$.

The predicted contrast tests whether the signed reading follows this product across one crossing. Supplying the same physically electric comparison on the admitted products, a measured electron unit, and coverage of isolatable or confined sectors are separate premises of OW-01 and OW-12. The current experiment provides the custody, independent signed calibration and positive door control for this test. Two earlier analyzers on the incident flight do distinguish source programmes using marked receipts. Those outcomes do not calibrate a before/after fringe on the mobile P→Y surplus. [Earlier analyzers on the weighed flight](../../two_analysers/README.md) [Electrical calibration](../../../../../../../openwave/charge/coverage/central/optical_product/catch/residue/ELECTRIC.md)

Run `python3 -IBS read.py` for the paid-ticket and outlet checks on both collars and senses, the circular and cyclic predictions, unequal-drive control and uncertainty calculation.

[A paid clock comparison at the same P and Y stops](../receipt_phase/README.md) measures a recurrent phase and tests both proposed ratios for that instrument. Its pulses come from funded inquiries. The coherent electric drive in this prediction remains to be qualified.
