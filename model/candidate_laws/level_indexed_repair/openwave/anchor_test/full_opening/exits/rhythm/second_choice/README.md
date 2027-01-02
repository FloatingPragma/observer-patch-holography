# Two readings at 4720 and the limit of a qubit fit

**2a and 2b · OW-03, second measurement.** Let 4720 choose when to spend one unit after its first new receipt. Two preparations give exactly the same distribution of **entire signed contact books at 4720** on the early test. The later test distinguishes them perfectly. In a two-dimensional quantum description they differ by a relative phase of π. A classical description using two bits also fits. With two units 4720 can read both bits on one copy. That larger set of observations rules out the qubit as a complete description of this experiment.

[Predicting the paid answers from three observers’ records](THREE_CLOCKS.md) · [Dimension proof and wider preparation control](DIMENSION.md) · [Native contacts](contacts.json.gz) · [Check the records](read.py) · [The two original tests](../../../../../../openRSI/thermal/shells/PAID_RETURN.md) · [Matching the untouched inputs](../../../../../../openRSI/thermal/shells/NESTED_GAPS.md)

## A choice during a single release

Use the bounded Level 202 opening 1477, placement zero and stock one. Clear 8,192 each at 732 and 2124 together. Release one unit elsewhere. B = 4720 counts its own new entries from credit 329. On the untouched copies below both 5170 and B have identical signed histories across the releases, including all delivered input data at each observer. The names in the first column are laboratory choices, hidden from B. No restart is needed between the arrival and the intervention.

| Release | Early bit E | Late bit L | Entries 9, 11, 12 on the two-unit test |
|---|---|---|---|
| 5636 | 0 | 0 | ba1 |
| 5873 | 0 | 1 | bc1 |
| 3142 | 1 | 0 | ab1 |
| 6114 | 1 | 1 | bac or bca |

Use a, b and c for receipts from 4505, 4509 and 4941. A digit names the numbered outgoing door. In the **early** test fund B once after entry 3, at credit 331. E is one if 4505 pays B at credit 333. In the **late** test on a fresh copy, fund B once after entry 7, at credit 333. L is one if 4941 pays B at credit 334. The first bit predicts the relay answer on the original copy. The second predicts whether three receipts at B fall strictly between the first two at 5170. This comparison concerns causal order.

The laboratory prepares four pools. For each bit and each value, use one copy of each of the two rows with that value. Give the two rows equal weight. For example, compare the pool 5636 and 3142 against 5873 and 6114. Both give half of each early answer. The late answer changes from always zero to always one. These are frequencies on a supplied balanced preparation.

The reader checks **every** placement of a single unit after one of B's twelve untouched entries. For each fixed placement the complete signed book at B depends on precisely E for entries 1–6, precisely L for 7–8 and neither for 9–12. Any two books for the same bit value agree byte for byte at that placement. Thus even feedback based on signed postings before choosing the cut adds no further question. The comparison excludes an intervening time standard, silence, remote queries and extra payloads. The one-unit settings and the separate two-unit test below preserve the counts of each signed contact at B across the four releases for each fixed setting.

## What the phase statement means

Treat the four pools as the only preparations. A qubit fits all these single-unit tests. Represent the two E pools by the orthogonal states |0⟩ and |1⟩. Represent the L pools by (|0⟩ ± |1⟩)/√2. Read the corresponding basis and output the observed book for that setting and answer. Use the fixed book for an uninformative setting.

The relative sign follows **if** a single qubit carries all preparation dependence. Perfect discrimination of each opposing pair forces orthogonal supports. In dimension two these are pure states and the corresponding binary effects are projectors. The cross odds of one half force the two L states to have equal component magnitudes in the E basis. Orthogonality then forces their relative phases to differ by π. This uses the quantum probability rule as part of the fit. There is no claim of deriving that rule, a freely advancing phase or a rest frequency.

**Change the budget.** Give B two units together just after entry 1, at its first receipt. The last column recovers both bits on the same trial. Reversing receipt priority changes the order of two receipts in the last row. All four histories have identical counts by signed contact on this test. A single qubit with no other preparation information cannot give these results. Recovering E and L with one measurement would make the two sharp projectors marginals of a common measurement. Every joint effect would have to be supported on the intersection of two distinct one-dimensional eigenspaces, hence vanish. The classical pair (E,L) gives the exact joint outcomes. The two-bit account already predicts the one-unit readings without a quantum assumption. On the four pools the higher budget therefore gives an operational limit on the restricted qubit fit. If the four individual launch labels themselves are available as preparations, the qubit already fails at one unit. Any two labels differ in at least one sharp answer, so their four state supports would have to be pairwise orthogonal.

## How much does a joint reading cost on the wider panel?

Of 28 originally selected releases, 19 match all the untouched inputs of 5873 at 5170 and B. Keep the 11 on which the early test gives B exactly 13 entries. All 11 give identical per-contact totals for the early and late tests. The separate tests still recover both target bits. The panel, instruments and decoding rules are retrospective.

**Three units suffice.** At B give two units immediately after entry 2 and one after entry 12. Decode entries 11, 13 and 18.

| Three entries | EL |
|---|---|
| 02c or a2c | 00 |
| cac | 01 |
| b2a | 10 |
| acc or b2c | 11 |

Outside this panel 3323 has exactly the joint book of 3142 yet a different early bit. The choice of preparation matters.

**Two cannot guarantee both bits on these 11.** Admit units only at B after local postings. A threshold crossed within a batch acts when that batch commits. The observer sees signed contacts alone. Before the first grant every book is identical, so the first cut j is fixed. Trying no grant fails. For each j the reader gives two releases with different answers and the same complete book after one unit. They therefore choose the same second cut k, if any. Check every k from j through 13 including a double grant at j.

* For j = 7 use 5628 and 5873. For j = 8 use 3142 and 5638. For every other j use 3142 and 5628.
* The joint books for the chosen pair still agree except when j is 2 or 3 and k is 6. To distinguish that pair the second grant must then be spent at 6.
* Through entry 6 the same records occur on 5636 and 6114 for j = 2, or on 5873 and 6114 for j = 3. On that second pair the forced grant gives identical books for different answers.

This proves the bound even for adaptive choices. A zero-error random choice would have to succeed on the same finite panel with its coins fixed. The argument concerns a single trial with no access to other copies.

Run `python3 -IBS read.py` for the archived comparisons and exact continuations. With simulator dependencies run `python3 -IB read.py --native` to compare every new signed posting at B on the 143 single and double purchases and the 12 three-unit tests including the outside control, under both intake priorities and both traversal directions. Repetitions test reproducibility.
