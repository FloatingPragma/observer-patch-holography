# Does the local reading transfer to new purchases?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** We tested two ways for 69 and 96 to identify the increase of the longest chain of matched payments between two intake closes. Both local rules based on undisturbed signs made errors on the new preparations. The [active two-unit test](README.md) gave the right answer on all 254 available comparisons, including the 19 longer intervals. It requires a reference run with the same preparation.

[New ordinary copies](neighbours.json.gz) · [Matched interventions](interventions.json.gz) · [Native acquisition](neighbours.py) · [Replay and exact bounds](passive.py)

## A test without a second copy

Take the same five local credits as in the [paired experiment](README.md#preparation-and-readings). Keep only cuts that end an intake followed by an issue and a later intake. The target is the change of the chain count calculated from joined, unaltered books. At the cut the observer knows its own identity and credit. It retains a bit from earlier signs, waits for the next five entries of its own journal and reads their signed partners. It can use a fixed five-entry window without knowing the payers on a separate copy. This is a delayed reading. Some windows extend beyond the close whose count is being recovered.

These are the rules chosen on F before testing the other purchases. Count backwards with the starting receipt as entry 1. Rule A asks whether an odd number of entries 4, 14 and 15 are receipts. Rule B asks whether an even number of entries 4 and 23 are receipts. Keep the answer as one bit. This specifies which entries to consult in a retained journal and how to combine them. No claim about the memory required to maintain a moving window follows.

| Starting credit | Next five entries | Reported increase |
|---|---|---|
| 69[73] | `−98 −96 −44 +44 +96` or `−96 −44 +44 +96 ±98` | 4 |
| 69[91] | `−96 −44 +44 +96 +98` or `−44 +44 +96 +98 −98` | 4 |
| 69[82] | `−98 −96 −44 +44 +96` | 4 for yes, 2 for no |
| 96[81] | `−131 −71 +71 +131 −69` | 4 for yes, 2 for no |
| Any other case | Any other sequence | 2 |

**Five later entries are necessary on F** for a common reader of the earlier signed history, identity, credit and these later signed partners. At 69[91], F base and F27 have identical local signed histories through the first four later entries. The fifth is +98 on base and −98 on F27. Their chain increases are four and two respectively. Without any earlier signs, even five entries cost at least four errors across F.

## Transfer and failures

Use [S and D](../REPORTS.md#what-each-observer-has) and [F and P](../COUNTING.md) from the earlier experiments. For the new panel N, start on F base, then independently add 0, 1 or 2 units at stations 44, 71, 98 and 131, in that order in each four-digit label. These are additions at the original purchase. They precede any test grant at a later credit. All 81 ordinary runs and their tests matched between traversal orders.

| Menu | Purchases | Available comparisons | New complete local records | Errors A | Errors B |
|---|---:|---:|---:|---:|---:|
| F | 161 | 785 | 324 | 0 | 0 |
| S | 161 | 787 | 258 | 0 | 0 |
| D | 161 | 785 | 135 | 0 | 0 |
| P | 15 | 74 | 53 | 0 | 0 |
| N | 81 | 254 | 239 | 26 | 23 |

A complete local record here includes observer and cut credit and the entire local signed sequence from purchase to clearance split at the cut. Each distinct such record counts once at first occurrence in table order. Across 2,685 comparisons there are 1,009 distinct records by that convention. The table reports exact comparisons. The rows are neither independent statistical trials nor disjoint preparations.

For an input to count as previously seen, require the same observer, credit, five entries and rule-specific bit on F. On N, A fails on 18 of 94 previously seen inputs counted with multiplicities and 8 of 160 others. B fails on 20 of 96 previously seen inputs and 3 of 158 others. Both fail on 23 comparisons. They disagree only on the following three.

| N purchase | Credit | A | B | Matched chain increase |
|---|---|---:|---:|---:|
| 1100 | 96[81] | 4 | 2 | 2 |
| 2122 | 69[82] | 2 | 4 | 4 |
| 2212 | 96[81] | 4 | 2 | 2 |

**The active test on N.** After the passive comparison, we fixed the paired test prediction before repeating these preparations with grants at the stops. Of 405 candidate cuts, 151 lack the required pair of intakes. There are 47, 57 and 61 comparisons at 69[73], 69[82] and 69[91], then 47 and 42 at 96[69] and 96[81]. Wait through the intake covering the original payers, as in the [reference protocol](README.md). Three issues with two units identify a chain increase of two. More issues identify four. The three-unit version uses the same threshold. The four-unit version predicts exactly three or six.

| Chain increase | Issues with +1 | With +2 | With +3 | With +4 | Comparisons |
|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 3 | 3 | 129 |
| 2 | 2 | 3 | 3 | 3 | 106 |
| 4 | 4 | 5 | 6 | 6 | 14 |
| 4 | 3 | 4 | 5 | 6 | 5 |

The control with no intervention rejects the two short rules on these preparations. The successful paired test observes responses to extra funding. It uses no elapsed-time calibration and does not infer the duration of a silent visit.

## How many earlier signs does a passive reader need?

Retain the same observer, starting credit and five later signed partners. Choose a common list of past positions in advance. At each selected position read only the issue or receipt sign. Allow any lookup table on these data. The following limits were derived after seeing the records.

| Comparisons | Number of earlier signs | Smallest possible maximum backward position | One sufficient list |
|---|---:|---:|---|
| F | 2 | 23 | 4, 23 |
| F | 3 | 15 | 4, 14, 15 |
| All five menus | 4 | 42 | 10, 18, 34, 42 |
| All five menus | 5 | 39 | 10, 12, 20, 30, 39 |
| All five menus | 6 | 30 | 4, 5, 8, 20, 25, 30 |

**Proof.** The shortest past since purchase contains 53 entries. Compare every pair with matching observer, credit and next five partners but opposite target answers. Form the set of positions among the last 53 where the two past signs differ. A fixed list works exactly when it hits every such set. For the lower bound choose a remaining set of smallest size, branch on each allowed position it contains, remove all sets hit and recurse with one fewer choice. Every solution follows one branch. The replay verifies all displayed lists, excludes each shorter reach at the same budget and excludes one fewer sign than the first budget on each panel. Even reading all signs at positions 1 through 14 on F, or 1 through 29 on the combined panel, leaves a pair unresolved. This gives limits for a finite measurement class. A rule using partner identities in the past or choosing positions adaptively needs its own test.

Run `python3 -IBS passive.py` to check the signed histories, forecasts, interventions and finite search. Run `python3 -IB neighbours.py` with the model dependencies to reacquire the 81 ordinary preparations and 1,016 intervention branches per traversal order. The [original native replay](acquire.py) also still checks the earlier panel.
