# One grant moves two signed readings to either receiver

**At relay 119336151, one grant at 119336146 sent the whole regional reading to 119336148 or 119336144.** The relay received on credit 1 and paid on issue 1. The chosen receiver gained the pair $(1,0)$ on credit 1. There was a trace at the source. Source and relay retained opposite local changes that sum to zero. [Books and task prices](books.json.gz) · [Independent reader](check.py) · [Acquisition](acquire.py)

## 2a and 2b · Who can still spend the grant?

Prepare one resident at source S and relay U. Aim S at U and U at either other neighbour T. Both targets start vacant. Admit one unit at S, then allow ordinary clearance. Separately start all three arms and U with one resident each, keeping each target aimed at a vacant neighbour V away from U. Every ticket has an unmarked sender and recipient entry. On separate copies after admission and each payment, the observers buy their three tasks through positive prices, recovering stock and ready door by the [previous calibration](../../README.md).

| Comparison against that opening | S | U | T | Who has one payable task? |
|---|---|---|---|---|
| Admission at S | $q$ | 0 | 0 | S |
| S pays U | $q$ | 0 | 0 | U |
| U pays T | $q$ | $-q$ | $q$ | T if initially occupied, otherwise nobody |
| T pays V on the occupied run | $q$ | $-q$ | $q$ | Nobody |

Here $q$ is the pair of stock coefficients common to the three arms, with both entries counted modulo three. The measured changes include the ready doors. The first payment leaves the signed change at S. After the second, region $\{S,U\}$ has zero net change and T has the entire increment. On T's first sale V receives the unit but gains zero on both meters. This separates regional transfer from an intrinsic charge accompanying each payment.

All eight nonzero pairs occur. Testing one relay per pair, every ordered choice of distinct arms and both receiver priorities gave **96 catches and 96 onward sales**. Control relay 119334421 instead faces the three different pairs $(0,0),(2,0),(1,0)$. For instance, funding 119334426 there gives $(1,0)$ at the source. Turning U toward 119334422 gives $(2,0)$ at T and turning it toward 119334514 gives zero. All 24 active control trials and 108 blanks are included. Physical collars of widths four and six produced identical books. The checker verifies the full Level 202 contacts of every participating station, including price probes. No used door is an artificial boundary.

## 1 · Which meters survive the comparison?

Work on the sheet with downward lane 0 and upward lane 1 inside the depth-nine refinement of prefix 227, placement one. Ground every collector and every exterior **stock** coefficient. Impose the [three-door inventory equations](../../../CLASSIFICATION.md) even on working exterior neighbours. The [certificate](profiles.py) checks the physical chart with the reciprocal address recurrence. The 262,144 homes contain 639 upward and 382 downward collectors. Seven more downward collectors touch the rim.

For down coefficients $Q$, collect their three-neighbour sums as $H=(1+X+Y)Q$. Only upward collectors may have a nonzero sum. Each candidate $H$ must vanish on $Y=-1-X$. The formal quotient must vanish on down collectors. These are linear constraints modulo three. The reverse equation for up coefficients uses reversed coordinates and permits the seven exterior collectors. The two ranks are 637 of 639 and 389 of 389 respectively. The checker reconstructs both free solutions and verifies every nontrivial neighbour equation directly. This gives exactly two independent profiles $p,q$, supported on 3,990 and 20,145 down stations. The smaller is the unique one up to sign confined to child 910. There are 5,341 working relays with three identical nonzero pairs. No two charged sites are adjacent.

## Why these thirds cannot be subdivided

Suppose a grounded stock and door meter modulo nine conserves every allowed payment. Let its stock weights $r$ reduce on this tile to $a p + b q$. Allow arbitrary exterior weights. Multiply $3r_u=\sum_{v\sim u}r_v$ by $p_u$ and sum over down sites. Each neighbouring working up site is inside the tile. Its $r_v$ is a multiple of three, and the sum of the incident $p_u$ is also a multiple of three. Collectors carry zero. Hence $p\cdot r=0$ modulo three. The same holds for $q$. The measured chart gives the dot-product matrix $\left(\begin{smallmatrix}0&2\\2&0\end{smallmatrix}\right)$ modulo three, forcing $a=b=0$.

Thus a nonzero reading in this family cannot be three equal exposures of a conserved additive ninth on the same stocks and doors with this grounding. Other phase couplings and wider coarse profiles remain open. These results assign no electric unit. [A different complete Level 5 calibration](../../../ordinary_source/phase_subdivision/README.md)

Run `python3 -IBS check.py` for the exact certificate and archived records, and `python3 -IB acquire.py` in the model environment for native replay.
