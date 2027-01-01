# A continuing entropy rate on local clocks

**2a and 2b · OPH-15 and OW-26.** After its eighth issue in each round, observer 0 can tell whether **33 and 7 together** can recover the order of two purchases. When they cannot, their record has exactly two possible exteriors. Counting those rounds at 0 predicts the entropy slope of their joint books with a coefficient of $\ln2$ nats per missed order. The prediction holds for arbitrarily long runs, with no reset and no further label supplied.

Changing how often this happens leaves every numbered path frequency fixed, even grouped by the leaf buying that round. The same four observers record the same work per buyer and exactly the same receipt totals. A change in their correlation survives.

[Replay and finite checks](rounds.py) · [54 continuous banks](rounds.json.gz) · [Earlier timing experiment](OPENNESS.md) · [Cost of further purchases](ORDERS.md)

[A single deposit](ENTRIES.md) samples the four-home lists on an enlarged apparatus and shows which forecasts can differ even with equal list frequencies.

[Timing two changes](TIMED.md) tests how much the first question at a leaf can reveal about that entropy slope.

## Where a round ends

Use the reversed [four homes](PULSE.md#what-33-will-hear) on Level 2, seed 2026. Use each of the 54 recurrent openings with one resident unit per home. Write $s$ for the four opening doors in order 0,7,33,65. They are also the first issue doors the four observers can compare. Initially only 33 carries a label.

There are six choices for a round. Pick a leaf $c$ from 33, 7 and 65. The **early** program gives 0 one grant, then $c$ three, then 0 four. The **late** program gives $c$ three, then 0 five. Early and late refer to 0's first grant. Clear each purchase to 640 before the next one. Begin each bank with one early round at 33. This is the only preparation round. Then run all six choices on the same bank. Across the 54 banks the replay checks 3,024 cleared purchases.

| Home | Receipts | Issues | Where the observer closes a round |
|---|---:|---:|---|
| 0 | 4 | 9 | Its ninth issue |
| Leaf buying three times | 3 | 6 | Its issue answering the third receipt |
| Each other leaf | 3 | 3 | Its issue answering the third receipt |

The reader divides each continuous signed book at these local marks without using the grant order. It matches every subsequent entry to the original route survey. All homes complete whole turns. They end with the same doors and resident amounts, no open payments and the label everywhere. The [initial marked runs](openness.json.gz) also give the same issue and receipt doors, with some different payloads. This proves the table by induction for **any** concatenation of the six choices. The collector retains payments and has no book. The prescriptions for funding and clearance are supplied. The observers need no common time coordinate.

## What 0 knows before its last issue

First condition on the opening $s$, as recorded in the preparation round. One signed round at 0 separates all six choices at fixed $s$. Read the two leaf books at 33 and 7 as the inside $X$, the other two as the exterior. The funded leaf is known from $X$ by counting direct issues, even when it is 65. Thus $X$ has either one or two completions. Write $M=1$ if both orders give the same $X$ and zero otherwise.

Observer 0 can read $M$ **without being told $s$ or the buyer**. Group the 324 calibration rounds by 0's own signed prefix. At seven issues there are 315 groups of which four have conflicting answers. At eight there are 321 groups and none conflict. The ninth issue changes neither figure. The reader constructs this lookup by comparing the answers from the leaf books, and also verifies both rotated choices of inside. Of the 324 choices, 156 have $M=1$ for each specified pair.

## The ceiling at every length

Consider $N$ rounds after preparation at a fixed opening. The full records number $6^N$ since every choice is possible again after each round and 0 separates them. Every inside history has
$$
 d(X^N)=2^{\sum_i M_i}
$$
possible exteriors, since the compatible local choices can be made independently and the books can be split at their own marks. Uniform counting of the joint records therefore assigns the inside history probability $p^*=d/6^N$. Let $p$ be any distribution on inside histories from this menu. With natural logarithms the [finite record bound](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) gives
$$
 H_p(X^N)+\ln2\,\mathbb E_p\sum_i M_i
     =N\ln6-D_{\rm KL}(p\Vert p^*).
$$
This includes correlated choices. Independent equal odds fill the boundary for every $N$. For every two-sided differentiable change there, the entropy slope per round is minus $\ln2$ times the slope of the fraction read at 0.

With openings uniformly represented, the fair mean of $M$ is $156/324=13/27$. For independent rounds at each opening use conditional entropy given the measured opening and average the identities. Even if the two inside observers omit the initial comparison of all four doors, the difference in their total entropy is at most $\ln54$ by the chain rule. Thus their **entropy rate** for independent choices at each fixed opening agrees exactly in the limit with the conditional one. The rate is per three receipts at each leaf or four at 0.

## A change invisible in every path count

Vary the **joint** probabilities of opening and program by the amounts below. Each cell starts at $1/324$. Keep every other probability fixed and use $|t|<1/324$. Equivalently keep the opening weights and make the indicated changes multiplied by 54 in each conditional menu. Repeat the modified menu independently at that opening.

| Opening | Buyer | Program | Change | $M$ for 33 and 7 |
|---|---:|---|---:|---:|
| 0000 | 33 | Late | $+t$ | 0 |
| 0000 | 7 | Late | $-t$ | 1 |
| 0222 | 33 | Early | $-t$ | 0 |
| 0222 | 7 | Early | $+t$ | 0 |

Here is a direct check. At 0000 if 7 is the buyer, its first two grants pay collection. Its third pays 0. Whether 0 buys before or after them, all three grants are spent before 7 receives anything. In either order 33 receives three times and simply turns once. But with 33 buying, 0's initial payment to 33 in the early program reaches 33 before its own purchases. In the late program 33 has already spent three grants on its first receipt. At 0222 the early grant at 0 reaches both 33 and 7 before either can purchase. In the late program the chosen buyer makes at least one purchase before receiving.

For either buyer in the table, the eight complete numbered paths at 0222 early are the paths at 0000 late with the **last path moved to the front**. The replay verifies both rotations. Thus even retaining $c$ and the carried labels, all 87 path counts summed over the openings keep their means. So do the 51 counts without $c$. They give the full directed work table. Five grants at 0 and an average of one at each leaf give the [same work per grant by buyer](ORDERS.md#charging-for-the-inquiry), squared ranges $5/9$ and $2/3$, and work volume $1/18$ throughout. The comparison is pooled over openings. It does not fix every path frequency separately within each opening.

**A check entirely at 0.** Count rounds in which the very first entry is a receipt from 7. The fraction falls from $1/6$ to $1/6-t$. Of the four changed cells only 0000 late with 7 buying has this first entry. Thus on this comparison the first entry alone predicts the same change as the eighth-issue decoder. The entropy rate of 33 and 7 has derivative $+\ln2$ in $t$ at zero. With 20 copies per cell and one moved copy in each pair of cells, the count falls from 1,080 to 1,079 in 6,480 rounds. The finite entropy increase follows by comparing the integer products of $m^m$ for the conditional inside counts $m$. The earlier [label contrast](PULSE.md) alone cannot explain this reading. Every payment after preparation carries the same label.

The result is for the stated set of programs. It does not derive equal funding odds, or the allowed programs, from the repair rule. If a fixed proper volume and the stationarity theorem apply to this inside and this variation, the boundary area response per round must be $-\ln2/\eta$ at positive entropy per area $\eta$. Work ranges alone give zero. A physical identification of the region, the volume and an independent area reading are still required.

Run `python3 -IBS rounds.py` for the recorded comparison or `python3 -IB rounds.py --acquire` in the reference environment for the 54 banks.
