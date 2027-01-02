# What can U still buy between receipts?

**2a and 2b · OW-03 and OW-30.** U can pay twice at entry 27, cannot pay at entry 29 and can pay twice again at entry 31. Both [earlier quantum fits](JOB_LADDER.md) assign a positive chance of paying twice throughout that interval. They fail as exact descriptions of this purchase between receipts. A larger model fits the short record, including the refusal. The [choice experiment](CHOICE_PRICE.md) tests what happens when the recipient keeps its ticket.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=blind-jobs) · [Purchase test](between_jobs.py) · [144 releases](between_jobs.json.gz) · [60 follow-ups](between_held.json.gz) · [Model](purchase_clock.py) · [A second choice](JOINT_CHOICES.md)

## The purchase

Take the [same releases and clocks](EXTERIOR_CHANGE.md). On each of 204 releases take 16 fresh copies, one at the end of each intake from 9 to 16 and one after each immediately following group of payments. U asks for two ordinary jobs with no new funds. Count the successes. On the copy only, add one grant for each refusal, one at a time, and pay the missing jobs. The reader checks the branches against U's prefix in the untreated release and the recipients' tickets, including the funded retries. A refusal leaves no ticket of its own. The required grants and the successful payments make the deficit checkable.

| U on the first Level 202 patch, ordinary priority, occupied opening 1 | Local entry | Jobs before extra grants |
|---|---:|---:|
| C and then P have paid U, ending at P5 | 27 | 2 |
| U has paid C and S | 29 | 0 |
| C and then S have paid U, ending at S5 | 31 | 2 |

The [service rule](../../../../../SPEC.md#opening-and-service) leaves one resident. The first group spends the opening surplus of one or two. Each subsequent group of at most three receipts buys exactly that many outgoing payments. There is no further funding at U on the original. Thus the spare copy can pay the smaller of two and the unspent surplus, which is fixed by U's book. This gives certainty conditional on the prepared history. One sample alone could never exclude a positive probability.

**Results.** Before extra grants U could buy two jobs on 800 intakes and one on 832. All 1,632 copies after a completed payment group required both grants. The service rule already forces this result because U retains one resident and has spent the surplus. There are 6,528 successful tickets including retries. The acquisition selects completed service groups. No one reads elapsed time from a service step. If a physical apparatus can only ask at intakes, the earlier result on that domain stands.

## Why retiming the refusal cannot rescue either example

Use the same autonomous evolution, fixed second-job question and midpoint S clock as in the two [eight-level examples](JOB_LADDER.md#two-checks-that-would-separate-the-fits). For the occupied 1100 preparation put $x=\pi(t-P_5)/T$, $c=\cos x$, $s=\sin x$. Expanding the two Fourier overlaps gives the following chances of two successes, from P5 through S5.

| Energies | Chance | Lower bound |
|---|---|---|
| Original | $(1+c^3+s^3)/2$ | $(2+\sqrt2)/4$ |
| Raised | $(1+(c+s)(1-cs-4c^2s^2))/2$ | $(2-\sqrt2)/4$ |

In this quadrant $c^3+s^3\ge 1/\sqrt2$, $cs\le1/2$ and $c+s\le\sqrt2$. Both minima occur at the midpoint of this arc. U's entry 29 lies strictly inside it and the law fixes the chance there at zero. The refusal rules out these extensions because both give a positive chance of two jobs throughout this interval. It supplies no timestamp inside the interval. A detector that changes when the funds are spent evades the test.

## A clock that can fit the short record

The [external comparison](EXTERIOR_CHANGE.md) admits the following dates. Keep S halfway from one P to the next. In units of $T/48$ use the signed receipt dates with the slot correction, shifting all exterior dates by three. This preserves signed path totals and the equalities for repeated passages. Each forward passage remains positive. Pin the last outgoing entry anywhere strictly between 0 and 14 of these units after each intake.

The code checks local order and issue before receipt in the enrolled books. For each new mark it computes the latest pinned predecessor and earliest pinned successor. All new marks lie on U's own chain in strict order. These inequalities suffice jointly, since any unpinned events can be placed in topological order in the intervening open intervals. This works for 12 original and 35 previously compared Level 202 releases at ordinary priority. On these records the registered P and S receipts finish the intakes. Reversed priority need not have this property. The timing witness uses only the enrolled comparison. It gives no measured quarter period.

**Choose 12 of the 48 units.** The successive questions now lie a quarter period apart. Label each answer by jobs available, capped at two. Keep the [proposed grant conversion](JOB_LADDER.md) $\epsilon=\pi\alpha/T$ and count the measured saving at Y as a difference in mean energy. On levels $E_j=j\epsilon/2$ use the following three groups.

| Indices | Answers in cyclic order | Mean in grants |
|---|---|---:|
| 0, 4, 8, 12 | 2010 | 3 |
| 2, 6, 10, 14 | 2010 | 4 |
| 1, 3, …, 15 | 20201010 | 4 |

On a group of size $n$ take the Fourier basis with vector $r$ having coefficient $\exp(-2\pi i r k/n)/\sqrt n$ at the $k$th index, counting from zero. Since adjacent indices differ by $16/n$, evolution by $T/4$ advances $r$ by one up to a common phase. Group all basis vectors carrying the same answer into one projector. One measurement works for every group. The preparation and first eight answers select the starting vector. These are supplied quantum dynamics and probabilities. A classical cycle also fits.

## What the new readings require

**Energy.** Blank 1 gives **2,0,1,0,2** between P5 and P6 inclusive. The [five-reading proof](../../../../../openRSI/phase_marks/QUARTERS.md) applies directly. Above the common ground $E_{\rm blank}T/\alpha\ge3\pi$ for **all** choices of the three interior dates. Equality forces equal quarters. Unequal gaps cost more than $19/2$ in these units. At equal quarters the [finite word bound](../../../../../openRSI/phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) also gives at least $7\epsilon/2$ for the eight-mark pattern on occupied 1. The table attains the blank minimum and the one-grant difference. These are costs of running the whole assumed passive system. The experiment measures the saving at Y, leaving the energy conversion and material rest energy open.

**Dimension.** At equal quarters assume a single autonomous evolution and a fixed measurement giving certain answers. Write $Q$ for one step. Let $A_i$ be the $i$th translate of the initial support giving 20201010. Let $B_i$ be the $i$th translate of the span of the blank and paid quiet supports giving 20102010. Different means imply $\dim B_i\ge2$, even for mixed states.

* $A_0,\ldots,A_7,B_0,\ldots,B_3$ are pairwise orthogonal. For each pair shift both indices by the same integer until the known readings differ. For instance $A_2$ and $B_0$ differ four steps later. Undo the shift by unitarity. Different certain answers to one measurement have orthogonal supports. The reader enumerates all pairs.
* Thus 16 dimensions are necessary and sufficient for these short passive readings and the mean difference. At equality $B_4=B_0$ because it is orthogonal to every listed space except $B_0$ by the same test. Unitarity then gives $A_8=A_0$. The measurement is constant on each space. All answer probabilities must repeat after eight steps.

**Limits.** On the earlier 60 changed releases this gives the same 58 continuations, one miss and one unassigned start. This reuses the earlier intake data. The intervening zeros follow from service. On the complete Level 5 sphere the repeat already fails by S7 on occupied 1 and 2. The [longer P record](../../../../../openRSI/phase_marks/PERIOD.md) also defeats short cycles. An autonomous quantum fit to a finite purchase record establishes neither a rigid material frequency nor its dispersion.

Run `python3 -IBS purchase_clock.py` and `python3 -IBS ../../../../../openRSI/phase_marks/quarters.py`. With the simulation dependencies `python3 -IB between_jobs.py --renew` reacquires both archives and checks the decompressed bytes.
