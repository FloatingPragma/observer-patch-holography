# Three fresh answers, a signed total with earlier receipts

**After the same pulse from 1940, grants of signed total +2 and −1 leave every new ordinary payment inquiry with the same answers. Sixteen observers with no source sign can recover the exact integer from their earlier entries and a fresh survey.** At 32676889 both runs give twenty new credits. Its second local entry during funding already separates them. Waiting until clearance loses this distinction on the compact payment channel.

This tests the [36-donor calibration](../../../../../../README.md) as a candidate for charge on an independently tested product. A signed total reconstructed from the preparation can be useful for balancing a reaction. Assigning it to a particular product needs a separate comparison.

## 2a and 2b · Where to start the clock

On the ordinary Level 202 chart, start with 73 occupied workers in the detector region and X = 32676889 vacant. In the principal preparation a release at 1940 reaches X after 5,165 payments. X opens its book with a receipt from 32676876. Start the comparison there. The other openings use the opposite circulation with opposite priorities (5,167 payments), no release, and a single local substitute at 32676876. The lengths describe matched transfers. Each station uses its own ordered issue and receipt entries. No elapsed times are inferred.

On separate copies admit the grants together and let ordinary service clear. No additional gates or labels intervene. Give each of 85 survey workers two fresh grants on one copy and read its first outgoing door. Two service halves suffice even at a vacancy. On another copy give X one grant and follow it to clearance. The survey and probe books agree **within each pair**, including all working stations outside the detector. Earlier entries can differ. The check includes a blank and one grant each at A = 32676866 and D = 32676894. These three give distinct survey readings on every opening.

| Pair after 1940 | Grants | Signed totals | Payments | To collectors | Earlier X credits |
|---|---:|---:|---:|---:|---:|
| Opposite | 45 / 42 | +45 / −42 | 616 / 619 | 3 / 0 | 5 / 5 |
| Odd | 51 / 48 | +3 / 0 | 407 / 188 | 4 / 1 | 5 / 3 |
| Equal funding | 26 / 26 | +6 / −18 | 674 / 674 | 0 / 0 | 2 / 2 |
| Difference three | 94 / 91 | +2 / −1 | 3,013 / 2,530 | 8 / 5 | 20 / 20 |

In the last pair X receives from A. It then pays through door 2 in the first arm and hears from D in the second. After clearance X reads `01 02 03 05` in both surveys and `01 05 02` in both single probes. Codes 0–2 denote paid doors and 3–5 denote incoming positions in local priority order.

## 1 · What the new words alone can determine

Let $q_i$ be +1 or −1 at the 36 signed donors and zero elsewhere. Let $S$ sum the signs of the subsequent grants with multiplicity. Fix any one opening. Consider any reading determined solely by $S$ for **every** finite sequence of signed grants and clearances. Allow any common inquiry using only new compact payment words after final clearance, including adaptive decisions and any number of stations.

**Exactly the functions of $S$ modulo three can be read this way.** The last pair uses only signed donors. The independent [replay](read.py) verifies equality of every working holding, ready door and restart lane, with identical priorities and zero masks. The [ordinary service](../../../../../../../../../service.c) uses none of the historical counts to select its next payments. Induction gives identical new words on any common continuation. Before starting the inquiry, append grants of arbitrary signed total $k$ to both arms and clear. The answer must agree at $2+k$ and $-1+k$. This proves the period without assuming linearity. The survey below attains all three residues.

This is the mathematical rule with terminating service and enough journal capacity. Pre-cut books, absolute counters, carried historical dates and first-door reports, collector balances and funding metadata are separate channels. The proof applies on this opening even if an inquiry reaches the entire sphere. The earlier [neighbourhood theorem](../../../../../../neighbourhood/panels/README.md) instead asks for immunity to distant grants on all openings.

The pairs come from a [list of full turns](turns.json). For turn difference $z$, the required difference of grants at a working site is $3z_i-\sum_{j\sim i}z_j$, taking $z=0$ outside the list. [Program](program.py) puts the positive and negative parts on opposite arms, adding 25 common positive grants in the last pair. This construction proposes the comparison. The replay checks the actual legal service order, all issue differences $3z_i$, collector losses and the final lane. In the odd pair the only odd differences are three grants each at 32676932, 33358340 and 33360932. Thus no additive binary reading of the fresh books can assign odd value to all three even if every other site's value is left free.

## 2a · Restoring the signed total

There are 49 working neighbours of signed donors. Seven have three donors of the same sign $t$. The other 42 have one of each sign and one neutral neighbour. Put $a_i=q_i-\sum_{j\sim i}q_j/3$. This gives $q_i$ on the donors, $-t$ on the seven, zero elsewhere. Choose one working payee $r_i$ for each nonzero $a_i$ as in [the meter](meter.py).

For ready door $h$ leading to $v$, start at $b_i(0)=0$ and set

$$b_i(h+1)-b_i(h)=q_i-q_v-3a_i\,{\bf1}_{v=r_i}.$$

Three steps sum to zero over the integers. A payment changes $\sum_i(q_i s_i+b_i(h_i))$, with $s_i$ the current holding, by precisely $-3a_i{\bf1}_{v=r_i}$. A grant changes it by its sign. All signed workers hold one at both cuts. Therefore, with $B=\sum_i b_i(h_i)$ read by the survey against its blank,

$$S=\Delta B+3\sum_i a_i N_{i\to r_i}.$$

The first term alone gives the residue. For +2 and −1 it reads 2 twice. The weighted counts of earlier payments are 0 and −1. The seven neutral stations count the designated receipts from 21 donors and their own designated issues. Six more hear two remaining donors each and three hear one each. This gives the integer with **16 neutral books**, without their grant totals or any donor's earlier book. An exhaustive cover check makes 16 minimal for one listening neighbour per donor.

For charge quantization the distinction matters. A cyclic group of order three admits a half of every element, including $2(-1)=+1$ modulo three. An odd integer recovered from old receipts forbids equal integer halves only if that same calibration applies to the isolated products and the residual is neutral. Neither the grant signs nor this counter establish that electric identification.

## Replay

[Plan](PLAN.md) · [Compact books](books.json.gz) · [Acquisition](acquire.py). Run `python3 -IBS read.py` here for the independent chart, payment and counter checks. Run `python -IB acquire.py` in the project environment for native acquisition at both collar widths, compared with the archived books. The checks reject any paid truncation at an artificial boundary. The preparation is a finite controlled region of Level 202.

[Charge calibration with live exits](pointer/README.md) uses 55 and 144 positions to resolve full turns. Seven exterior observers can reconstruct all five inlet counts without the interior books.
