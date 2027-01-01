# One reserve, three questions and a fourth test

**2a and 2b · Bounded Level 202, seed 1486.** Give 23 one extra unit. Depending on when 23 releases it, 40 can read the initial placement, the grant setting or the relative phase. One return arrives a turn earlier or later. On six balanced preparations the three questions give exactly the probabilities of three perpendicular qubit measurements. A fourth question at the **same price** rules out that qubit for the full experiment. A classical account works throughout.

[First 800 records](reserve.json.gz) · [Another 640](middle.json.gz) · [Acquisition, readings and enumeration](reserve.py) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-questions)

## What 23 does

One unit starts at either 21 or 38. To distinguish the alternatives on copies before release, buy the first issue from each worker separately. The occupied worker needs one extra unit, the other two. The reader checks this against the [original purchases](../books.json.gz). The two placements are mutually exclusive. At the later relay **both sides pay**.

Use [settings A and D](ADVANCE.md). Changing the setting advances the four-unit grant at 8. The other grant stays scheduled at 38. Find the same two intakes at 23 by its local coincidence count. Each side still pays once across the pair. In the first intake 38 pays just when the initial unit was at 21, and 10 pays just under D. The two side pulses are aligned when they pay together. Choose a rule for the reserve in advance.

* **P, relative phase.** Release in the first of these two intakes in which the sponsor is the only payer.
* **Z, placement.** Release in the first intake if 38 is absent.
* **T, setting.** Release in the first intake if 10 is absent.

If unused, release in the next intake after the pair. No rule reads a preparation label. As controls put the same unit unconditionally in intake one, two or three of this window. All grants follow the incoming payments and precede service. The apparatus supplies these rules and the funding. The [clearing-payment experiment](CLEAR.md) identifies an individual payment by a different registration.

## What 40 reads

Count one turn per three issues. Starting at the sixth gap between successive receipts find the first gap of two turns, or a second consecutive gap of one. In the former case read the three gaps beginning there. In the latter take the two short gaps and their predecessor in chronological order. This uses only 40's signed record.

| Release rule | A, unit at 21 | A, unit at 38 | D, unit at 21 | D, unit at 38 |
|---|---|---|---|---|
| P | 221 | 212 | 212 | 221 |
| Z | 221 | 212 | 221 | 212 |
| T | 212 | 212 | 221 | 221 |
| Always first | 212 | 212 | 212 | 212 |
| Always second | 212 | 311 | 212 | 212 |
| Always third | 221 | 311 | 221 | 221 |

For P, Z and T write yes for 212 and no for 221. In four returns spanning five turns, the third return falls three or four turns after the first. For a fixed opening, priority and schedule there are exactly **two complete signed books** across all twelve cases of these three questions. The book for yes is identical wherever yes occurs, and likewise for no. This equality includes the prefix and the rest of the 160 turns. With the latest receipt marks from 19 also available, each question distinguishes all four inputs. The counts below refer to the signed issues and receipts alone.

The six preparations each take the two columns agreeing on one answer, once each. For example, the aligned preparation uses A with 38 and D with 21. The opposite preparation uses A with 21 and D with 38. **Both give each placement once.** P distinguishes them with certainty. Either of the other questions gives each answer once. Interchanging the roles of the three questions gives all 18 comparisons. These are frequencies in chosen pairs. No random outcome sampler or amplitude rule enters the service. The selection and equal weights of each pair are supplied.

## Why a fourth test matters

Represent the six preparations by the two poles of each of three perpendicular axes. The three corresponding two-outcome projectors give exactly the table above on these pools. Conversely in a qubit, perfect discrimination of opposite preparations forces orthogonal pure states and their projectors. Equal cross probabilities then force the three axes to be perpendicular.

Now release the same reserve unconditionally in the third intake. The reading 311 picks out A with 38. Its frequency is one half on each yes preparation and zero on each no preparation. In the axes just determined, any effect for this event would have to be

$$
E=\tfrac14(I+\sigma_1+\sigma_2+\sigma_3).
$$

Its smaller eigenvalue is $(1-\sqrt3)/4<0$. No qubit effect can give these probabilities. Even allowing errors on this fourth test while keeping the three calibrations exact, the smallest possible worst probability error is $(1-1/\sqrt3)/4$, about **10.57 percentage points**. Indeed for $E=pI+r\cdot\sigma$ the worst error is $|p-1/4|+\max_i|r_i-1/4|$. Positivity requires $\|r\|\le p$, so the error is at least $|p-1/4|+\max(0,1/4-p/\sqrt3)$. Equality at the minimum uses $p=1/4$ and all $r_i=1/(4\sqrt3)$.

Four classical possibilities suffice. They also give a four-dimensional diagonal representation. If the three equal mixtures of opposite poles are represented by the **same density matrix**, four dimensions are minimal for the expanded table. To see this, restrict to that matrix's support. Each opposite pair has disjoint supports by perfect discrimination. In rank three one member of each pair has rank one, contributing an eigenvalue of one half to the common mixture. That eigenvalue is unique at rank three. The same pure state would therefore be certain for two different questions, contradicting the half frequencies. Ranks one and two already fail. This dimension statement concerns the specified input and output data, with no extra preparation label available to the measuring device.

## All deterministic release times in this window

For each of the four first-intake words choose one of the three intakes. There are $3^4=81$ rules. The relay can distinguish the four words before spending anything. For a fixed input only the actual release time affects the service. The reader verifies that a contingent release produces exactly the same eight signed histories and sponsor reports as the matching fixed release. Thus the three control rows suffice to enumerate the rules, including decisions that wait for the second intake. The rule has no other output or feedback to the network.

For an outcome seen on $k$ columns its qubit effect must have scalar coefficient $k/4$. Its vector coefficient is one quarter of the sum of the columns' three signs, with yes positive. This follows by averaging on the opposite pairs. The four sign vectors have squared length three and pairwise dot product minus one. Taking one or three of them gives vector length $\sqrt3/4$, outside the allowed radius $\min(k,4-k)/4$. Taking two gives length one half, on the boundary. Zero and four are constant. Hence every nonempty outcome must take two columns or all four.

Only A with 38 can yield 311. Avoiding this singleton requires paying first in that column, giving 212. Each other column can give 212 in two ways or 221 in one. Thus eight rules are constant. Six more give one of P, Z or T, two ways each. The remaining 67 have an outcome outside the qubit description. Reporting the chosen release time in addition to the signed book could reveal further distinctions.

## What was checked

Ten matched openings, including the opposite arm, two receipt priorities, four inputs and six rules give 480 trials per schedule. The first runs used $m=23,47$ and five rules. Before running $m=32$ we fixed the six predictions in the table, including the previously untried middle release. All 480 comparisons at that delay and the 160 additional middle controls at the original delays agree. Forward and reverse service traversal reproduce all 1,440 histories. The new delay tests the same four-turn recurrence. It does not sample a new class of sources.

The open question is which measurements, preparations and conditioning a physical system can sustain. This example establishes a restricted probability table and its failure on a larger domain. It gives no general Born rule, incompatible state update or calibrated energy. The [finite adequacy theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/50de691ffe56b4f5fc8767bed647ac0b95585dbd/Lean/EventAlgebra/QuantumAdequacySurface.lean) requires more than effect probabilities.

Run `python3 -IBS reserve.py` here. With simulator dependencies, `python3 -IB reserve.py --native` repeats both archives.
