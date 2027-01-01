# Which reading will survive the next payment?

[An outside observer detects two pulses](outside/README.md) · [How an earlier count reveals the relative timing](outside/COUNTS.md)

[An outside clock finds the moved payment](WITNESS.md) · [A delayed question distinguishes two mixtures](WITNESS.md#a-single-delayed-question-about-the-three-preparations)

**2a and 2b · Two bounded Level 202 placements and a separate complete Level 4 instrument.** F can select eight dates as the payments arrive. One earlier receipt matters. Two detectors agree on all 24 immediate tests on every completed book. On 48 of 256 books they predict different answers one payment group later. F and the payees can settle the difference using their own records.

## A decision on group 84

At F 663005 compare openings `01leaf` and `07four` in the [original records](../books.json.gz). U is 662994 and V is 663006. On the second placement F is 1727667, U is 1727676 and V is 1728332. F counts groups with one receipt from P. A group closes on the first intake of the next group. U and V each record whether F paid them between consecutive triples of their own issues. Both versions of all 104 pairs agree on all 288 books, including the [32 additional histories](../slow.json.gz).

Use the [earlier lag calibration](../../../../../../../../../../../../../openRSI/measurement/clock/RECIPROCITY.md#the-measured-correspondence). At index $j$, compare U's bit at $j$ with V's at $t=j+\ell$. The current agreement and those two and one indices earlier have weights 1, 2, 4. Call their sum $v$. The first available reading is at the **close of group $t$**, even though the index is $j$.

| F's record | 01leaf | 07four |
|---|---|---|
| Lag and first 7 after the moving sample | 2 at index 82 | 2 at index 82 |
| All triples $(v,U_j,V_{j+2})$ from 37 through 82 | identical | identical |
| Did U get paid on group 83? | yes | no |
| Codes at the close of groups 84 to 89 | 7 7 7 7 7 7 | 7 6 2 1 5 7 |

By group 84 U's answer for 83 is already available to F. It has yet to enter an aligned pair. There are **six** ambiguous prefixes even keeping the placement, lag, index and complete aligned sequence from 37. One extra bit is necessary in the worst case with that information and sufficient throughout this family. Earlier history outside this interval or a different reader may also distinguish the preparations.

## Choose now, compare later

Choose the preparation $i$ from Z, L, R, M, N (0, 1, 2, 4, 7). Use the [measured signs](../../../../../../../../../../../../../openRSI/measurement/clock/RECIPROCITY.md) $c_i(v)=(-1)^{\mathrm{popcount}(i\mathbin{\&}v)}$. An agreement means $c_i=c_3$. The later test never enters selection.

1. Admit indices 37, 40, 43, 46. On 49, 52, 55, 58 admit agreements only. Each set of four traverses the measured cycle in reverse order.
2. When a 7 first appears after 58, admit it if F paid U in group $t-1$. Otherwise skip this one 7. Admit subsequent 7s at least three indices from the last admission. Stop when agreements balance disagreements. End the attempt after group 104 even if incomplete.

The eight admitted codes use disjoint U bits and disjoint V bits within each sample. The trigger, delayed checks and different settings can consult overlapping records. There is no assumption of independent draws. F uses neither a grant date nor a later window to choose an earlier reading. The 32 controls without the late unit never finish.

**What forces the count?** Require a complete first cycle, at most one further moving cycle, equal numbers of agreements and disagreements, the shortest common sample and reciprocity with Z. Z has four initial disagreements, so eight dates are necessary. Four stopped agreements suffice. Z agrees with each other setting twice in eight. Each other setting starts with two of each answer. Its stopped dates are disagreements, so it needs both second-cycle agreements. The two initial disagreements already exhaust its two matches to Z. This forces two stopped dates. The assumptions fix the multiplicities. They leave the individual dates open. Stride three and the rule above realize them without counting a sample twice.

Keep the original $c_i$ and read the next four codes on F's book at the indicated delays. For preparation L the agreement counts are

| Test on the later code | 0 | 1 | 2 | 3 | 4 groups later |
|---|---:|---:|---:|---:|---:|
| Z | 2 | 2 | 2 | 2 | 2 |
| L | 8 | 5 | 2 | 5 | 8 |
| M | 5 | 8 | 5 | 2 | 5 |

Every completed book gives these counts. Skipping the check on U leaves the **same eight starting codes** for every preparation. It changes the one-group L return from 5 to 4 in exactly the 48 transient cases. The remaining 208 pass either way. The [replay](read.py) checks every preparation, all 24 columns on the three earlier junction mounts and all five delays. The comparison uses the junctions' measured responses on copies. A delay is a difference in F's local group count.

## Does the active operation give the same answer?

On the [two-stage Level 4 instrument](../rails/README.md), write each admitted code once using its four input bits. Compare the terminal records under two straight commands, one half turn followed by straight, or two half turns. For each of the five settings on all 256 books the decoded outputs match the codes actually read by F **zero, two and four groups later**, respectively. This is a comparison of two experiments. A supplied encoder matches F's codes to the five tested openings. No payment travelled between the placements.

For M the eight codes have multiplicities 1, 1, 2, 2, 2 in order 1, 2, 5, 6, 7. The complete joint records of 1982 and 1928 have the same three frequencies (3, 3, 2 out of eight) under all three commands. Observer 2494 receives mask 7 on **6, 4, 6** of the eight. With matched input labels, its record agrees with the original on **8, 2, 8**. A command swapping only the first pair gives the same two reference records even input by input, but 2494 now agrees on all eight. The extra detector resolves this ambiguity at fixed spending.

The second turn acts on the first turn's deliveries. The intermediate observers keep their earlier records. A classical permutation already explains these measurements. The preparation rule, encoding and relay permissions are supplied. Quantum coherence, a dynamical selection of these frequencies, and a common conversion to duration or energy remain open.

## Scope and replay

The trigger was found by inspecting the books. To test its schedule dependence, use the [two local counters](../../PROOF.md#two-local-counters-suffice). While P and D each supply one payment per group, Y can only receive from F and its other two doors are sinks. Starting with the [source opening](../acquire.py), let Y spend at most three excess units in cyclic order. F receives two plus any Y payment, spends up to three and returns at most one to Y. Apply any grant after F pays. This projection reproduces every archived pair through 104. P and D each start at 321 and can issue three per group through the deadline even without returns.

Vary the two door placements, eight F extras, two Y openings, six distinct early grants including zero, and all single-unit F grant groups 64 through 87. In **4,608 projected schedules**, the first 7 predicts a steady run in 4,032 and the sequence 7 6 2 1 5 7 in 576, exactly distinguished by U's bit. All give at least two groups of follow-up after the final admission. At the same deadline the fourth follow-up for Z is unavailable in 48 schedules with grant 86 and 72 with grant 87. All 256 completed original books have the full four, with the last needed group 104 for Z and 98 for the other four preparations.

Run `python3 -IBS test_live.py` for the [prefix and control checks](test_live.py), `python3 -IBS read.py` for the records and finite schedule check, and `python3 -IB transfer.py` for the [active comparison](transfer.py) with NumPy and a C compiler. The last check reuses the verified response for each code and command. Repeated lookups count no new settlements.
