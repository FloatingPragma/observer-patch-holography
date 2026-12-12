# Does a sharper energy selection make the current a free speed?

**The higher of two selected energies gives the smaller mean squared current.** On the Level 202 three-site comparison the energy rises by more than 0.9676 exchange units and the squared current falls by more than 0.1526 squared pitches per squared exposure. An added load cost reverses the order of the current readings. In both cases the measured current fluctuates between energy levels, even while its stationary mean is zero.

[Exact enclosures](lines.py) · [Independent dressed swaps and controls](test_lines.py) · [Two-reading shell test](../dressed_charge/VELOCITY.md) · [Four electric listeners](LISTENERS.md)

## Preparation and readings

Use [footprint 79044661257994](README.md) in `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The original sharp preparation gives a negative single at A, observer 1553752664. On a replica keep the partner out of the experiment. Use B, observer 1553752667, and C, observer 1553752665, as vacant receivers. The [route receipt](route.json) gives the electric changes on A to B and B to C, in thirds of the elementary charge. From a zero opening the three alternatives have readings $(0,0),(3,0),(3,3)$ when the lower is at A, B or C. Keep the field words coherent with the positions. Reading the links sharply during the comparison would change the test.

The following are **calculated probabilities on a supplied instrument**. Park all other contacts and the free field update. Let $S_{AB}$ and $S_{BC}$ be the full swaps including their flux updates. Use simultaneous unit exchange gain and the same squared-link cost on all copies. Let $g$ multiply the squared load contrast summed over both active links. The first experiment sets $g=0$ and the control uses $g=8$. In A, B, C order the dwell generator is

$$
H=I-(S_{AB}+S_{BC})/2+\operatorname{diag}(0,1/4,1/2)+g\operatorname{diag}(1,2,1).
$$

Supply an ideal spectral filter for a single line of this generator after launching at A. The launch probabilities in the table show which lines the filter can select. A matched set of copies can measure the mean energy from the two odd-exchange probabilities, the squared field readings and the load contrasts. These are restored preparations of a guide, with time in exchange exposures and positions measured in pitches. No free motion after an ordinary repair or physical energy above vacancy is assumed.

Use $X=\operatorname{diag}(-1,0,1)$ and the instantaneous signed current $V=i[H,X]$. The following operator identity gives observers a two-part test:

$$
V^2=\tfrac12(P_B+P_{\text{odd}}),\qquad
P_{\text{odd}}=\tfrac12(I-S_{AB}S_{BC}S_{AB}).
$$

B checks occupation. On a matched copy with the same line selected, the observers coherently compare the three-swap word with doing nothing and count the odd outcome. The word exchanges A with C, restores the intervening label and carries the corresponding fluxes. This measurement requires the relative phase between the two end alternatives. The tests are orthogonal projectors, and their counts add without double counting.

| $g$ | Energy | Probability from A | B occupied | Odd | Mean squared current |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.175732 | 0.634775 | 0.266985 | 0.116787 | 0.191886 |
| 0 | 0.803300 | 0.266985 | 0.098240 | 0.862554 | 0.480397 |
| 0 | 1.770968 | 0.098240 | 0.634775 | 0.020660 | 0.327717 |
| 8 | 8.469910 | 0.993203 | 0.003597 | 0.441824 | 0.222710 |
| 8 | 8.971618 | 0.003597 | 0.003200 | 0.558170 | 0.280685 |
| 8 | 17.308472 | 0.003200 | 0.993203 | 0.000006 | 0.496604 |

**Precision.** For each simple eigenvalue $e$ of $H$, its projector is $\operatorname{adj}(eI-H)/D'(e)$ where $D(e)=\det(eI-H)$. At $g=0$, $8D=8e^3-22e^2+15e-2$ and the mean squared current is $(32e^2-56e+15)/(32D'(e))$. The calculation encloses the three roots in disjoint positive rational intervals and bounds each projector reading over its interval. All widths are below $10^{-12}$ before rounding the table. With added absolute errors below 0.48 per energy and 0.076 per squared-current reading the first reversal would persist. These are resolution thresholds. No sampling trial or physical detector accuracy enters them.

## What does the reversal exclude?

For a one-dimensional free particle at fixed positive total energy $E$, every mixture of momentum signs has squared speed $c^2(1-R^2/E^2)$ at common signal speed $c$ and rest energy $R$. This is nondecreasing with energy. [Lean `balance` and `speed_order`](../dressed_charge/Velocity.lean) check the kinematic implication. Adding a common energy offset preserves the order. At $g=0$ the two upper lines violate it, excluding the joint interpretation of these line energies and these current fluctuations as the free energy and squared speed of one such particle.

The control shows why passing that test alone is insufficient. At $g=8$ use $E=e-3.8647320746$, $c^2=0.5330161509$ and $R=3.5137525419$ in the same formula. The three fitted values reproduce the means to within $10^{-8}$. This uses all three readings and supplies no held prediction.

For either $g$ write $P_e$ for a line projector. Directly $P_e V P_e=0$ because $H$ acts as $e$ on both sides of the commutator. All the squared signal on a line therefore comes from matrix elements to **other** energies. Averaging $V$ in the Heisenberg picture over any exposure $T>0$ gives $(X(T)-X)/T$ with norm at most $2/T$ because $\|X\|=1$. A conserved free velocity would survive such averaging. This instrument measures bounded motion on a finite guide. The comparison leaves open the rest energy of the charged candidate on a separately calibrated free branch.

Run from the RER root.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance.lines
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance/test_lines.py
~~~
