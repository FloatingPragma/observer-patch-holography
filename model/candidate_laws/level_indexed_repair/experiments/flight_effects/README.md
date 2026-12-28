# What one arrival and an earlier clock entry distinguish

Observer 8 received the same unit from the same payer on the same local clock reading in 502 native trials. On three preparations even its entire earlier notebook was identical. A new report from clock 13 nevertheless let 8 identify which preparation had been used. On two mixed preparations the opposite difficulty arose. All nineteen ways of selecting a reporting clock gave the same distribution of new readings, yet 8 could distinguish the two mixtures perfectly by comparing two entries in its own notebook. [Observer books](records.json.gz) · [Record-only verifier](check.py) · [Collider replay](replay.json) [Play the observer records in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=flight-effects)

## One common flight

Settle the complete Level 0 sphere under v0.1 with stock four, placement one and seed 1559. Give stations 15, 16, 26 and 27 one additional unit each. Let every batch clear before admitting the next. There are 24 fully serial orders and 51 other ordered groupings, including all four together. Once they clear, every working station holds one. The hands, holdings, masks, directed counts and local credit and debit numbers agree across preparations. Calling the native service at this cut without a release produces no new payment.

Give station 21 exactly one additional unit and follow its payments until collection. The working reserve stays home. There is only one surplus, so the original can be followed uniquely by matching each sender to its receiver. Its successive stations are 21, 6, 9, 6, 21, 32, 25, **8**, 25, 26, 17, 26 and 37, followed by the outlet. On payment seven, station 25 pays through side 2, directed ordinal 28, at its credit 81 and entry 165. Station 8 receives packed word 253 at its credit 96 and entry 194. All 13 payments and their dated, two-ended compact books (sender only at the outlet) agree in every run. Each named reporter occupies the native foreign-clock slot in a separate run. The physical addresses, doors, funding and schedule priority are preserved. The instrument reads the latest delivered foreign credit on the common receipt. [Native acquisition](acquire.py) · [Clock placement and matched books](../carried_reference/acquire.py)

## One receipt, three distinguishable messages

Braces in the table denote grants admitted in the same batch. Each row starts from the same cold opening. Observer 8's complete native journal from its opening through entry 193, including every previous delivered mark, is byte-identical on the three rows when reading clock 13. Its latest mark there is 93.

| Preparation order | Mark from 13 at 8's entry 194 |
| --- | ---: |
| 16, 15, 26, 27 | 95 |
| 16, 15, 27, 26 | 94 |
| {15,16}, 27, 26 | 93 |

For three equally enrolled messages and one fixed three-outcome detector, a message encoded solely as a qubit has average identification success at most **2/3**. If its states are ρᵢ and its decoding effects are Eᵢ, positivity gives tr(ρᵢEᵢ) ≤ tr(Eᵢ), and ∑Eᵢ = I has trace two. Observer 8's mark identifies **3/3** on the exact enumerated procedures. The operational channel includes the previously prepared stations along the route. They keep and pass clock reports during ordinary payments. Identifying the schedule from the arrival does not measure the travelling unit's intrinsic dimension.

## Independent implementations of three coarse readings

We chose launch 21, receiver 8 and these clocks after examining serial preparations. Before running any of the 51 batched preparations, we fixed these three predictions. Each held on **all 51**. The middle column describes mutually disjoint outcomes of one real detector. Each last-column test uses a separately placed reporter.

| Event | Clock 13 reported at entry 194 | Independent test at the same entry |
| --- | ---: | --- |
| Low | 93 | Clock 11 reports 102 |
| Middle | 94 | Clock 35 reports 54 |
| High | 95 | Clock 29 reports 79 |

Thus the low and high events, for example, have a single complete joint implementation with disjoint outcomes and an independently calibrated event on each other named clock. Their frequencies agree for **every mixture of these 75 procedures**, because the event identities hold on each procedure separately. The relative probability of choosing a procedure remains part of preparation. No random draw or Born weight was used to generate the primitive readings.

Clock choices 5, 11, 13, 27, 29 and 35 yield five distinct deterministic rows on the 24 serial preparations. The 51 batched procedures add a sixth, on eight preparations. Every pair of those six rows differs with certainty on at least one reporter. If one assigns a common density operator to each procedure and fixed POVMs to the reporters, the six supports must be mutually orthogonal. For a distinguishing outcome its effect acts as identity on the support giving probability one and as zero on the support giving probability zero. The dimension of that description is therefore at least six. A six-label classical account of these six settings suffices. This bound concerns the tested preparations and apparatus together, allows information already held in the stations, and assumes fixed measurements and a setting-independent preparation representation.

## Equal distributions miss a perfect distinction

Each mixture below enrolls its two component schedules once, with the same fixed launch on every trial. We found this pair on the six-clock table, then tested it on the thirteen remaining working odd reporter placements. In each of **all 19** settings the multisets of complete preflight journals at 8 agree, as do the multisets of the entire new receiver entry, including the delivered mark. When 25 itself is the named clock, its direct payment also reports its first door, which agrees on these ensembles. These equalities hold separately for each fixed, physically implemented detector. The two columns of *paired* readings show what 8 can learn by retaining history in the clock-13 setting.

| Ensemble | Preparation | 8 credit 93, entry 188 | 8 credit 96, entry 194 |
| --- | --- | ---: | ---: |
| A | 15, 16, 26, 27 | 93 | 95 |
| A | {15,16}, 27, 26 | 92 | 93 |
| B | 15, 16, 27, 26 | 93 | 93 |
| B | {15,16}, 26, 27 | 92 | 95 |

A trial belongs to A exactly when the pair is (93,95) or (92,93). The pair of entries distinguishes A and B on **4/4** enrolled histories. Comparing the entire earlier book with the new mark in each other reporter placement yields the same paired distribution for A and B. Nothing in this test requires comparing absolute clocks of different observers, access to the grant menu at the detector, or access to a future payment. Marginals alone fail as a criterion for equivalence of these preparation ensembles.

The same two local receipts give a sharp conditioning test. Filtering by the earlier mark preserves distinct later answers on the 75 enrolled histories. [Conditioning and the reset control](conditioning/README.md)

## What the finite Born implication still needs

The OPH finite Born bridge fixes a complete law of record probabilities. It requires a separately calibrated, positive, normalized matrix representation of each complete instrument, equality of probabilities whenever two implemented effects are equal, and a joint experiment with disjoint events for **every** coexistent pair of complex matrix effects. The theorem then identifies a unique density operator representing the event weights. It does not posit that agreement on a list of preparation marginals makes two preparations operationally equivalent. [Exact hypotheses](../../../../../Lean/EventAlgebra/OperationalBornBridge.lean#L122) · [Representation theorem](../../../../../Lean/EventAlgebra/OperationalBornBridge.lean#L214)

Here we establish event equivalence on a restricted commuting menu and show precisely how a proposed preparation equivalence fails. The finite table has a classical explanation based on stored clock readings. A quantum description of a mobile degree of freedom would need an independently specified set of preparations and instruments that respect the observer's usable memory, and a phase-sensitive outcome outside this clock account. The shared flight establishes a controlled part of OW-04. This experiment establishes no new full OpenWave row.

Run `python3 -I -S -B check.py` for a standard-library verification from the enrolled records. Run `python3 -B acquire.py` with the candidate's native dependencies to regenerate all 502 windows and compare the decompressed archive byte for byte. Both verify the bilateral route through collection. The archive keeps each distinct full preflight receiver book once, its digest for every observation, each complete new receiver entry, the common compact flight books and the preparation schedules.
