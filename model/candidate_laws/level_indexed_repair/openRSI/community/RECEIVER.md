# When R can rule out the two probes

**2a · [Local replay](receiver.py) · [Apparatus and books](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/README.md)**

On the two bounded Level 202 placements, R can distinguish the Z+ and M+ preparations at credit **6**. A qubit measurement still fits the resulting table. At credit **14**, R can reject that calibration using three possible reports. R need never ask the junction J or the private writers. Reducing the extra grant by one unit stops R just short of this test.

## Which information reaches R?

Keep the straight gate, the third V writer E and the single free release. Open with two units at each U and the indicated extra grant. The analysts know the enrollment, the observers receive no ticket number. Use local receipt counts, with no relative clock rate assumed.

| Placement | J | R | E | Grant | Late page | E report due |
|---|---:|---:|---:|---|---|---|
| Complete Level 4 | 1028 | 2051 | 90 | 51 at 1096 | 3 from 1053 | 3 |
| Level 202 widths 5 and 6 | 32674306 | 32674329 | 32677266 | 33 at 32674312 | 6 from 32676983 | 14 |

Call the three original signs in branch order $a,b,u$. J knows $z=abu$ on receipt three. R learns $a$ on receipt one, reading mask 7 as minus and 3 or 5 as plus. On receipt two, mask 3 means $ab=+1$. With mask 7, a page for pair 3 means $ab=-1$ and its absence means $ab=+1$. This determines $b$.

**Preserve the date of the page.** When $a=b=-1$, page 3 is absent on receipt two. If it appears on the late receipt in the table, $u=+1$. Absence through that receipt gives $u=-1$. R thus knows $z$ in this branch. On the due receipt, E's registered report $e$ gives $m=ab(-1)^e$, with zero meaning that no stamp has arrived. A missing due receipt supplies no value. The separate M books confirm the sign on every matched instruction.

The replay pairs sends and receipts, reconstructs pages and propagates the registered credit on all 64 straight instructions per placement and grant. It checks the full prefixes of R's operation word, retained pages and E reports in both directions against these labels. The labels distinguish every difference in these prefixes. No unrecorded packet contents enter.

| R's credit on Level 202 | Distinct prefixes | Information | Z+, M+ affinity |
|---|---:|---|---:|
| 1 | 2 | $a$ | 1 |
| 2 to 5 | 4 | $a,b$ | 1 |
| 6 to 13 | 5 | add $z$ on two minuses | $7/8$ |
| 14 | 10 | add $m$ everywhere | $7/16$ |

Level 4 passes directly from four to ten prefixes on receipt three. Reducing the grants to 50 and 32 leaves respectively four and five prefixes on the last receipt. These are exact censuses under supplied preparation weights. No claim about spontaneous frequencies is needed.

## Why these probes fail at different times

On each of the four orientations $(a,b)$, the joint counts on the [prescribed poles](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py) are as follows. Each pole has 32 tickets. On three orientations R sums over $z$. On two minuses R can keep both signs.

| Pole | $(z,m)=(+,+)$ | $(+,-)$ | $(-,+)$ | $(-,-)$ |
|---|---:|---:|---:|---:|
| Z+ | 2 | 6 | 0 | 0 |
| Z− | 0 | 0 | 6 | 2 |
| M+ | 2 | 0 | 6 | 0 |
| M− | 0 | 6 | 0 | 2 |

The [two-probe argument](SPLIT.md#how-this-changes-a-test-of-sharp-conditioning) from [Qian's filter proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/6584) and [Mayer and Knill](https://arxiv.org/abs/1805.04491) requires checking the probes first. Assume the entire input consists of two pure probes of amplitude overlap $c=1/2$, as in the public trine calibration. No correlated side information reaches the apparatus.

* **Preservation.** An isometry leaving both probes pure and unchanged must attach the same environment to each, by preservation of their nonzero inner product. This includes any copied journal. On Level 202 at credit six, R already sees two minuses with a late page on 8 Z+ tickets against 2 M+ tickets. Therefore this operation cannot both leave the probes intact and supply the journal.
* **Measurement with disturbance allowed.** For a single measurement with output distributions $p,q$, define the affinity $B=\sum_i\sqrt{p_iq_i}$. Necessarily $c\le B$ by Cauchy–Schwarz on each effect. Conversely, map the two probes to vectors with components $\sqrt{p_i}u$ and $\sqrt{q_i}v$ in orthogonal output slots $i$, with unit ancillas of inner product $c/B$. Their Gram matrix agrees with the input, so an isometry followed by reading the slot works. At credit six $B=7/8$. At credit fourteen $B=7/16$. Thus even a destructive measurement fails at the latter date.

R needs just **three reports**. Report $m=-1$, otherwise report whether R positively knows $z=-1$. The two rows are $(24,0,8)$ and $(0,6,26)$ out of 32. Their affinity is $\sqrt{13}/8<1/2$. The replay checks every binary grouping of the ten prefixes. The smallest affinity is $1/2$, attained by reporting $m$ alone. Random binary rules cannot lower it by concavity.

## How much error would change the conclusion?

There are two different questions.

**Two trusted pure probes, allow all reported frequencies to vary.** Combine slots with the same likelihood ratio. The rows are $(12,3,1,0)$ and $(0,12,1,3)$ out of 16. Grouping can only increase affinity and the groups can be split back using the same conditional proportions for both probes. For total variation at most $\delta$ per row put $x=16\delta$. For $0<x<0.04$ the largest possible affinity is

$$
B_{\max}=\frac{7+\sqrt{(12-x)x}+\sqrt{(3-x)x}}{16}.
$$

Move $x$ from the first to the last slot in the first row and vice versa in the second. At this candidate the derivative in each row is half the square root of the other row divided by that row, in probability units. Its largest and smallest entries are precisely the receiving and donating slots. Each row therefore maximizes its tangent linear functional over its allowed ball. Joint concavity proves the bound. The crossing of $1/2$ lies between **0.232% and 0.233%** total variation per row. This small tolerance matters when extending an exact census to sampled data.

**Four poles, allow any qubit preparations but keep the measured $m$ probabilities exact.** The best worst error is **1/16**. The certain opposite M outcomes force the two $m$ effects to be rank-one projections. All finer reports are then sampled from $m$ alone. At each fixed $m$ let $x,y$ be the fitted chances of two minuses with $z=+1,-1$. The conditional errors on Z+ and Z− are at least $\max(y,1/4-x)$ and $\max(x,1/4-y)$. Their sum is at least $1/4$. Both Z rows assign at least $1/4$ to each $m$. Summing over both signs gives total error at least $1/8$ across the two rows. A uniform orientation with $z=-m$ on two minuses attains $1/16$ on each of the four rows.

**Exact size for this one measurement.** Through credit 13 on Level 202 a qubit suffices. Draw the orientation uniformly and measure Z only when the record calls for it. At the final date even an exact refit must preserve $m$, so two dimensions fail. Three suffice by the [four amplitude vectors](SPLIT.md#a-tight-test-of-the-two-dimensional-account), replacing L by M and forgetting $z$ outside the two-minus branch. This fit covers four named preparations and a single measurement. It imposes no equality of densities for operationally equivalent mixtures. [Adding another choice and such an equality](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release/CALIBRATION.md) changes the problem. A classical draw from the ticket distribution explains all of R's reports.

The [source comparison](ENTROPY.md) uses the same instrument and a different census. Neither calculation supplies an undisturbed quantum degree of freedom, a freely recurring phase or a physical area response.
