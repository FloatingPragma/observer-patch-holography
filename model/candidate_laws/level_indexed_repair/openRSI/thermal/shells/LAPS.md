# Contact numbers can select either direction on the same two pulses

**2a and 2b · Observer comparison.** On the [same opening and paid paths](TWENTY_SIGNS.md), 381 and 1360 can compare the ordinal number on each directed contact. Keep all three signed postings of a receipt gap, their contacts, packet labels and the contact numbers modulo a common positive integer $m$. A station assigns positive durations by one fixed table of those readings on both pulses. Its table may also use any fixed number from zero through nineteen of the preceding postings in this format.

Let $t=r_{23}/r_{16}$ denote the change in 381's rate relative to 1360 under the same per-pulse affine comparison as before. These are the **exact possibilities**, requiring strict order for every receipt of both stations on both pulses.

| Contact numbers retained | Possible $t$ |
|---|---|
| None ($m=1$) | No fit |
| Parity ($m=2$) | Every $t>1$ only |
| Residue modulo three | Every $0<t<1$ only |
| Modulo four or larger, or full numbers | Every $t>0$ |

Give the two pulses independent affine origins. We assign no duration across clearances. The table uses just the specified local inputs, with absolute credit allowed only when explicitly added.

The contact numbers are already available to both ends of a payment. Keeping a residue and charging by a fixed table are extra hypotheses. In particular, taking a remainder modulo three does not preserve the parity measurement. These choices give opposite signs without any change of law. The comparison tests the proposed clocks. It does not establish the rate of a physical standard.

[Reader](laps.py) · [Paid paths](receiver_843.json.gz) · [Initial contact totals](two_wells.json.gz) · [Journal](../../../engine.py) · [Native delivery](../../../service.c)

## What actually repeats

Use bounded Level 202, seed 1477, placement zero, stock one. Clear 8,192 at 2124, then 23 single units at 843, clearing each. Pulse numbers start at one. Each position below indexes a payment path from zero. It provides order only. In the journal each contact has the sender, door and ordinal of that sender's issues through that door. Both stations read three such ordinals per gap, for receipt, issue and receipt.

| Gap | Station | Pulse 16 | Ordinals | Pulse 23 | Ordinals |
|---|---|---|---|---|---|
| I | 381 | 574–1244 | 1555, 1506, 1608 | 286–288 | 1557, 1508, 1610 |
| J | 1360 | 939–1207 | 2697, 2702, 2963 | 159–533 | 2699, 2704, 2965 |
| K | 381 | 318–568 | 1607, 1506, 1356 | 288–832 | 1610, 1509, 1359 |
| L | 1360 | 283–939 | 2445, 2701, 2697 | 653–655 | 2448, 2704, 2700 |

Through nineteen preceding postings every directed contact in the paired words agrees and **every ordinal** increases by two for I and J, three for K and L. Thus parity preserves I and J and forces an increase by the two reversed containments. Modulo three preserves K and L and forces a decrease. Erasing both distinctions requires both directions.

### Control for duplicated reports

The two designated reporters are 0 and 5. On pulse 1 each records three new receipts. Their credits go from $(642,548)$ to $(645,551)$. Neither is on any subsequent path. At 1360 both delivered maxima reach this last pair at pulse 2, position 155, local credit 8083. At 381 they reach it at pulse 3, position 26, credit 4498. Immediately before each arrival the pair was $(642,548)$.

From pulse 3 onward 843 starts with both final maxima and all five labels. Every next payer in the single live chain receives those maxima and labels before passing them on. No reporter advances. Hence **all 1,490 issues on pulse 16 and 1,595 on pulse 23** leave with the same maxima and mask 31. At either station the age of the last increase at receipt credit $c$ in local postings equals twice the difference from its recorded last-change credit. There is one issue and one next receipt per increment. This age just recovers a shifted local count.

From the end of pulse 4 through 23 the two stations and their six immediate neighbours each hold only pair page 8, written by that holder. The pages fill once. The [reader](laps.py) checks each writer stamp, including a priority control at 1360 where the stamp changes from 460 to 461. Every matched posting above, including its nineteen earlier entries, is later than pulse 4. Thus for each priority even including these transmitted pages and maxima in the word leaves all four matches intact when the contact numbers are erased. The ordinary journal at these stations exposes contact identities, ordinals, labels and the local dial. The native checks of the additional carried data do not assume that this journal displays a second time series. No fresh reporter frequency is supplied here. This conclusion concerns those fields on this preparation.

## Exact fits on the full orders

Write $X=381$, $Y=1360$. The first receipt credits on pulse 16 are 4516 and 8098. Subtract those constants at their respective stations. Let $x_i,y_i$ denote positive durations indexed by the resulting opening credit $i$. The first indices on pulse 23 are 7 and 10. For the moment let the indices be periodic modulo $d$.

On the compared gaps at each station the opening payer repeats exactly by residue modulo three. Whenever it repeats, all three directed contacts agree and their three ordinals advance by exactly the credit difference divided by three. The reader checks this on every pair of gaps. Thus for the three postings the contact test modulo $m$ gives **exactly** the partition by $d=3m$. It is also the partition by three-sector dial position with the completed lap number modulo $m$. An allowed table can ignore earlier history. Necessity even with nineteen earlier entries follows from the four matches above.

Choose units with $r_{16}=1$. Multiply Y durations by $t$ on 23 to compare in X units. All the required strict orders reduce to

$$
 y_5>x_0+x_1,\qquad x_2>y_6+y_7,\qquad
 t y_{12}>x_7+x_8,\qquad x_9>t(y_{13}+y_{14}).
$$

Indeed Y surrounds the first two X gaps on each pulse, then the third X gap surrounds the last two Y gaps. Conversely put X's third receipt at zero. Place Y's receipt at position 939 on 16 or 533 on 23 a positive amount later, smaller than both slacks on that pulse. Extend by the indicated durations in both directions. This gives all crossings, as the reader checks directly.

For completeness the **credit-only** test has a sharp answer for every $d$, including choices that discard the dial position. At $d=1,2$ the first two inequalities contradict each other. At 3 both directions are required. At $d=4,8,9$, $x_9$ repeats one of $x_0,x_1$ and $y_5$ one of $y_{13},y_{14}$, so $t<1$. At $d=5,6$, $x_2$ repeats one of $x_7,x_8$ and $y_{12}$ one of $y_6,y_7$, so $t>1$.

## Sharp variation needed even for a tiny rate change

At each station divide the longest local duration by the shortest, using all its compared gaps on the two pulses together. Let $C$ be the larger of the two ratios and set $q=\sqrt{\max(t,1/t)}$. For every allowed rate in the table the following strict bounds are **necessary and sufficient**.

* All cases require $C>2q$.
* For parity or modulo three also require $C>1/(q-1)$. The same extra bound applies in the credit-only test for $d=4,5,6,8,9$.

Multiply the first and fourth order inequalities. Lower-bound the two sums by twice the corresponding station minima and upper-bound the left sides by the respective maxima. This gives $C^2>4t$. The other two inequalities similarly give $C^2>4/t$. For parity one summand in each of $x_7+x_8$ and $y_6+y_7$ repeats $x_2$ and $y_{12}$ respectively. So the second and third inequalities imply $t>(1+1/C)^2$. Modulo three the first and fourth similarly give $1/t>(1+1/C)^2$. The same argument works whenever the credit residues force these repeats.

For sufficiency set $s=1/\sqrt t$. Give X price $C$ at residues 2 and 9 modulo $d$ and price 1 elsewhere. Give Y price $sC$ at residues 5 and 12 and price $s$ elsewhere. For $d=7$ or $d\ge10$ none of the expensive prices occurs on a right side, so $C>2q$ suffices. For $d=5,6$ with $t>1$ the second and third inequalities reduce to $qC>C+1$, while the others need $C>2q$. For $d=4,8,9$ with $t<1$ the first and fourth reduce to $qC>C+1$ and the other two need $C>2q$. Thus every allowed rate and contrast works. A table on full contact numbers may use the modulo-four construction.

For example, a parity clock giving $1<t\le1.01$ must assign one observer gaps differing by **more than a factor of 200.49**. This is a test of the proposed durations, independent of units. The two logical directions differ. Similar durations rule out such a weak increase under this hypothesis. Widely varying durations alone do not establish it.

## What happens at longer memory

The rate classification extends to all longer signed words. The sharp contrast formula above refers to the initial table and the credit-only rules.

* At twenty or twenty-one earlier postings, keeping no numbers or just parity still forces an increase. Every increase fits. With numbers modulo three or higher, every positive $t$ fits.
* At twenty-two or more, every positive $t$ fits even without numbers, whenever that much local history is available.

For the first necessity, I and J match through twenty-one earlier postings including contact parity and the checked extra payloads. The [signed-word witnesses](TWENTY_SIGNS.md) give sufficiency at twenty and twenty-two when numbers are omitted. They may also ignore extra fields or longer histories. For modulo four or higher use the short-word witnesses above.

The remaining case is modulo three with twenty earlier postings. Here $y_5$ and $y_{12}$ each have a unique word, as the reader checks. In particular the twentieth earlier contact separates L on the two pulses. Set $y_5=2t+3$, $y_{12}=3/t$ and every other Y gap to one. At X set credit residues 0 and 2 modulo nine to $2t+1$ and 3 respectively and all others to one. These prices satisfy all four inequalities for every $t>0$.

## A local small-change test

Whenever I and J repeat their durations, the second and third inequalities require

$$
 t>\left(1+\frac{X_{23}[284,286]}{I_{23}}\right)
   \left(1+\frac{Y_{16}[1207,1209]}{J_{16}}\right).
$$

Here each numerator is the duration of the indicated extra neighbouring gap. This holds also for the [twenty-sign rule](TWENTY_SIGNS.md). An increase at most one percent requires **both** local ratios below one percent and **at least one** below half a percent. Measuring just one ratio at or above one percent with a stable local standard would exclude that weak increase under the repetition hypothesis. No common phase origin or unit between stations enters either ratio. If K and L repeat, the corresponding bound on $1/t$ uses $X_{16}[568,574]/K_{16}$ and $Y_{23}[533,653]/L_{23}$. The timing standard for these local tests remains open.

Run **python3 -IBS laps.py** for the archived paths, ordinals, price checks and exact order witnesses. Run **python3 -IB laps.py --native** in the model environment to repeat the service under both priorities and traversals and check the additional reporter and page evidence. Neither run measures an independent duration.
