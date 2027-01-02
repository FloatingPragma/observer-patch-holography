# When do the two return paths fix the clock at 5170?

**2a and 2b.** The [parallel experiment](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/parallel/README.md) records which neighbours pay back first. Under the timing assumptions below, two delayed ties **with both departures before either return** suffice, with the simultaneous comparisons, to force one constant sector price. The predicted second fraction at 5170 on 4947 and 5172 is then $3/4$. A free three-dimensional clock giving the exact sectors would instead need those two delays to differ by at least **two complete ray periods**. This bound is attained.

[Exact reader](sector_races.py) · [Sector pairs](SECTOR_PAIRS.md) · [Two matching records](PRICE_LIMIT.md#a-comparison-that-needs-no-contact-balls) · [Possible exposure probe](SPLIT_SCAN.md)

## What transfers

Use bounded Level 202, opening 1477, stock one, placement zero after clearing 8192 together at each of 732 and 2124. Give a fresh unit at one of the 43 origins. From the selected receipt take the next two round trips to that observer. Keep disjoint interiors. At 5170 this leaves 17 cases each from new receipts one and four. At 4720 and 4300 take receipt one, giving 41 and 43. On a separate copy give the observer a unit at the selected receipt before it issues. Both departures are in one group. Of the 118 first intakes, 26 include both replies. Reversing priority reverses the order in each tie.

Make three hypotheses.

1. In the **untouched** trials, each step from one working receipt to the next costs $p_{ij}>0$, including handling and transfer. The ordered labels $i,j$ are the two workers' own credit counts modulo three, including clearance. A grant adds no credit. Use one relative table throughout. Entries are in row order from 00 through 22.
2. Both elapsed intervals transfer to the simultaneous comparison, up to a common positive scale and a common additive offset within that comparison. Thus a common handling time may be subtracted to start each interval at departure.
3. An intake group gives one effective date, with strictly earlier returns in earlier groups.

These hypotheses turn each payer comparison into a sign on the **untreated** price difference. No timing is read from the service schedule, and no answer rule for the purchases on 3508 is required.

## What the simultaneous comparisons fix

On 4947 and 5172 the complete signed record and delivered packets agree at 5170. For credits 216 through 218 the two successive intervals have prices $(X,Z)$ and $(Y,Z)$, where

$$
 X=p_{01}+p_{11},\qquad Y=p_{02}+p_{21},\qquad
 Z=p_{10}+p_{02}+p_{21}+p_{12}+2p_{22}.
$$

Write $t$ for the five first-minus-second differences on the following tied cases, all at new receipt one. Each pair lists observer then origin.

$$
 (4300,3321),\quad (4720,5166),\quad (5170,4511),\quad (4300,4300),\quad (5170,3142).
$$

The initial grant at 4300 in the fourth case starts with an issue. The selected cut is at the next receipt. These five rows are independent and exhaust the different tie rows. Write $D$ for the corresponding difference at 4720 on 5397. The reader checks the following identities in each of the nine cells, before fitting any prices.

$$
\begin{aligned}
 3Z-2X-8p_{02}-6p_{21}&=(0,-1,0,3,-3)\cdot t,\\
 6Z-X-14Y&=(-1,1,-2,4,-5)\cdot t-3D.
\end{aligned}
$$

Since $t=0$, $D<0$ and the first arm wins on 4947 at 5170, the exact feasible region is

$$
 X>0,\quad Z>X,\quad 2X+6Y<3Z<2X+8Y,\quad 6Z>X+14Y.
$$

For sufficiency normalize $Z=1$. The five vertices of the closed polygon, in homogeneous coordinates, are $(0,6,14),(0,3,8),(24,3,24),(18,3,18),(6,9,22)$. For each the reader supplies a nonnegative table satisfying all weak signs. At any interior point first subtract a sufficiently small multiple of the constant table's projection $(2,2,6)$, then express the remainder as a nonnegative combination of those rays. Adding back the constant prices makes every required inequality strict.

**Equal second fractions.** Requiring the same fraction on the identical inputs means $X=Y$. It leaves exactly $8X<3Z<10X$, or

$$
 \frac8{11}<\frac{Z}{X+Z}<\frac{10}{13}.
$$

For an explicit realization put $g=Z-3X,\ d=(X-g)/2$ and use

$$
 (d,d+g,d+2g,d+2g,d,d+g,d+g,d-g,d).
$$

The reader checks the boundary tables at $(X,Z)=(3,8),(3,10)$. Interpolating and scaling preserves all signs and gives positive prices inside.

**Sharp three-dimensional clock.** Require the [free sector test](MISSED_TURNS.md#from-certain-sector-readings-to-integer-constraints) at 5170, using fixed preparation, generator, detector and units across releases, stopped on new receipts on fresh copies. All consecutive gaps in thirds of the shortest ray period must be integers congruent to the same $b=1$ or $2$ modulo three. Thus $X\equiv Z\equiv b$. Conversely the displayed table has $p_{ij}\equiv d+b(j-i)$ modulo three and $2d$ is a multiple of three. Every closed path has even length by the alternating sides. The labels telescope, so every gap at consecutive local credits has residue $b$. A Fourier clock realizes them. The shortest $X+Z$ is 17 at $(4,13)$. Both sides of $3/4$ occur, for example $(4,13)$ and $(5,14)$, while equality would make $Z=3X$ impossible for either orientation.

## Two delays away from the early return

In the [additional trials](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/parallel/STEPS_PLAN.md) give 4945 one or two extra units when it receives from 5170. Use new receipt one at 5170 throughout this table. A delayed grant at 5170 is given just after its first issue. Each row records a **tie** between 4947 and 4945 at either priority.

| Origin | Extra at 4945 | Delayed | Untreated first gap |
|---|---:|:---:|:---:|
| 4947 | 2 | no | $X$ |
| 5172 | 2 | no | $Y$ |
| 4726 | 1 | no | $V$ |
| 4513 | 1 | no | $V'$ |
| 4726 | 2 | yes | $V$ |
| 3142 | 1 | yes | $Z$ |

The last entry follows from the fifth original tie, whose second interval has vector $Z$. Require one fixed unit at 5170 across these six comparisons and simultaneous departures in the four undelayed cases. Independent rescalings would preserve signs and lose the lag equations. Assume the first arm keeps its untreated price less a fixed handling time $H$, and the modified arm has repeatable departure-to-intake duration for each top-up. No pricing of individual funded steps is needed. The undelayed rows give $X=Y$ and $V=V'$. Writing $L_2,L_4$ for the departure lags with the two-payment and four-payment modified arms respectively, the last two rows give

$$
 L_2=V-X,\qquad L_4=Z-V.
$$

In both delayed rows the local signed prefix through the second issue agrees and there is no intervening return. Before the grant the untouched inputs at 5170 agree, including incoming packets. A deterministic lag based only on these inputs and the local grant would be the same on both, provided the remote setting and origin are withheld.

The third count identity is

$$
 3(V+Z)-4X-11Y=(-1,-2,1,4,-5)\cdot t.
$$

Thus $V+Z=5X$ and $L_2-L_4=-3(Z-3X)$. **Common lag forces $Z=3X$** without using the early reply or the tie on 4513. Adding 4513 forces all prices equal. The five tie rows with $X-Y,2V-X-Z,V-V'$ have a minor of absolute determinant 18 in the first eight columns and annihilate the constant vector. This fixes the previously untested middle gap as well, if the same table covers it. The [equal-exposure collision](EXPOSURE_PAIR.md) then obstructs an elapsed-time-only explanation of the full sector readings even in larger dimensions.

### Allow the two lags to differ

Keep the tie on 4513. The five tie rows plus $X-Y,V-V'$ have rank seven. Their kernel consists exactly of

$$
 2p=X\mathbf{1}+g(-1,-2,3,0,2,4,1,-3,-1),\qquad g=Z-3X.
$$

The two generators check directly. Positivity requires $-X/4<g<X/3$. The two boundary rays pass all weak comparisons, and the constant table is strict. On the 17 matched origins at both cuts, the complete intervals for first arms with 2, 4, 6 and 8 payments are respectively

$$
 X,\quad 2X-g,\quad 3X+g,\quad 4X+3g/2.
$$

The last occurs from credit 219 on 3142. A sharp three-dimensional clock forces $g$ even by integrality there, and $g\equiv X\equiv b\pmod3$. Hence $|L_2-L_4|=3|g|\ge6$ in period thirds.

**Attainment.** Use $(3,2,7,4,6,8,5,1,3)$, giving $X=8,g=2$. The four complete gaps are $(8,14,26,35)$ and the prices have residue $2(j-i)$ modulo three. Subtract $H=1$ from each gap for departure-to-intake time, including the matching modified arm of each length. For delayed departures use lags $(8,6,12,9)$ indexed by the first arm's length. The shortest arm now returns at 7 and is handled by 8. This fits all 118 simultaneous comparisons and all 408 first-intake tests at 5170 on the 17 disjoint origins, including both priorities, delays, top-ups and the order of any early reply. It is an assignment of durations to these comparisons. It uses launch information beyond the matching local prefix. The archive does not supply those lags or measure a free phase.

## A stronger transfer check

Independently, price each actual funded arm in the original simultaneous ties by its **posted** endpoint sectors. Use the selected receipt as the start for both issues. The two returns receive consecutive credit labels in priority order. Require each complete price to equal its own untreated counterpart. At the first, second, third and fifth of the five ties above the reader checks the signed prefixes throughout both paths. For either priority alone the four tie equations and eight transfer equations have rank eight and admit constant prices. They therefore force uniformity without the delay trials. This check requires the extra rule assigning a price to both issued paths from a single receipt.

Run **python3 -IBS sector_races.py**. It checks both parallel archive digests and reads the signed intakes independently. The [parallel reader](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/parallel/read.py) reconstructs every signed contact.
