# One predictor for all of 19’s records

**2a · Level 202, seed 1486 · PC-005056 and OW-03 calibration.** On the [704 settings](BOOK.md), 19 records fourteen different 100-bit sequences. For any single sequence, at most 81 classical states suffice to guarantee every bit. Require **one fixed update** across settings and let the initial memory depend on the preparation. The minimum for certainty is then **458 classical states or 458 quantum dimensions**. With 81, at most **128 of 704 settings** can be guaranteed. The first length at which 81 stops sufficing for a common predictor is 43 gaps.

[Reproduce the comparison](device.py) · [Two-state control](../two_states/CLOCK.md) · [Clock readings](../clock/threshold/README.md)

## What the observer can ask

Count the first 101 receipts from 8 on 19’s own book. For each gap write 1 if 19 issues one triple during the gap, 0 for two triples. Compare with a proposed autonomous device asked for one bit at a time. Before the first request a preparer may choose an initial memory for the setting. Each request is identical. Count all persistent information used by the fixed update, including any retained clock, random seed or environment that can influence later outputs. Fresh independent randomness is allowed. There is no subsequent input from the setting, a calendar, a controller or the output tape.

This tests whether a proposed predictor can reproduce the records. The actual observer receives traffic throughout. These deterministic settings give no probability law for nature and no lower bound on the memory of a driven receiver.

## The finite implication

Take any finite nonempty family of nonempty words. Form the set of their **distinct nonempty suffixes**. Keep a suffix if no other suffix in the set starts with it and continues further. Let M be the number kept.

**Necessity, including imperfect predictors.** For each kept suffix s choose a target word $w_s$ ending in s. Use the device memory just after the earlier bits of that word were produced correctly. Since the update is fixed, the probability of reading s from that memory is at least the probability $P(w_s)$ of the whole word from its prepared start. If the earlier bits have probability zero the lower bound is trivial.

The kept strings specify disjoint outcomes of one experiment. Ask repeatedly and compare the output with each string up to its length. No two strings can both match, since neither is a prefix of the other. In a d-dimensional quantum instrument the corresponding effects $E_s$ sum to at most the identity. One can sum the ordinary measurement effects through the largest length over all continuations of each string. Each normalized memory gives probability at most $\operatorname{tr} E_s$. Therefore
$$
\sum_s P(w_s) \le \sum_s \operatorname{tr} E_s \le d .
$$
A classical device is the diagonal case. Certainty requires $d\ge M$. With 81 states or dimensions some full word must have success at most $81/458$, even with a different initial memory for every word. This is a worst-case bound. The mean success need not obey it.

**Sufficiency.** Give each kept suffix one state. Emit its first bit and move to any kept suffix starting with the remaining string. Such a suffix exists because a nonempty remainder is itself a suffix and has a maximal extension. For the empty remainder any state works. Fix these choices once. Start each word at a state whose string begins with it. After any correct output the next state begins with the still required string, proving the claim by induction. The same construction on orthogonal memories works for a quantum instrument.

## What changes at the next receipt

For 19 there are 953 distinct nonempty suffixes and 458 survive the prefix test. The table repeats the calculation after retaining only the first j gaps of every word. A predictor correct through a longer horizon also works through every shorter one.

| Gaps j | 19 | 20 | 42 | 43 | 80 | 88 | 89 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum common dimension | 1 | 21 | 60 | 99 | 457 | 457 | 458 | 458 |

A separate control restricts the preparer to knowing only the shift. With first tick 20, three records agree through gap 42. Their first three ticks are 20, 21 and 39. The fourth occurs at 43, 45 or 47. At gap 43, between receipts 43 and 44, the first case gives 1 and the others give 0. No memory size can guarantee the correct answer from that common information. For a whole word the best worst-case probability with only the shift and sufficient memory is exactly $1/3$. The three outputs at this shift are exclusive, and each shift has at most three distinct words. Uniformly random initialization among the compatible words attains the bound. This is a choice of predictor, with no weighting of physical histories inferred from the archive.

The same ambiguity survives an additional reading at 19. Set the shift to zero. Hold priority, route, command and all three probe choices fixed. Change only the regular spacing from 2 to 3 to 4. In **64 matched triples** the 295 signed entries through receipt 43 and all 43 delivered marks from 40 agree within each triple. The mark at receipt 42 is 40 on 48 triples and 41 on 16, so this control includes both readings. The fourth tick occurs at gap 43, 45 or 47 respectively. A device given those local records as well as the held controls still cannot tell which spacing was set. An independent report of the spacing would resolve the three cases. This comparison does not test a device that continues to receive traffic while predicting.

## How many preparations can a smaller device cover?

For each nonempty subset of the fourteen words, compute M and count all settings giving one of those words. Necessity applies to the set a given device can guarantee. Sufficiency constructs a single device for each maximizing set. For example the two words with ones at $(20,21,39,43,47)$ and $(34,35,53,57,61)$ need 62 states together and cover 64 settings each. No third word fits in 81. In fact the number of settings that can be guaranteed remains 128 from 62 through 108.

| First dimension attaining the count | Settings certain | First dimension attaining the count | Settings certain |
|---:|---:|---:|---:|
| 1 | 0 | 255 | 512 |
| 48 | 64 | 306 | 528 |
| 62 | 128 | 310 | 576 |
| 109 | 192 | 326 | 640 |
| 123 | 256 | 377 | 656 |
| 172 | 320 | 391 | 672 |
| 186 | 384 | 444 | 688 |
| 239 | 448 | 458 | 704 |

Run `python3 -IBS device.py`. The reader extracts the words from the signed books and compares the individual dimensions with the [single-word calculation](sharp.py). It checks all 16,383 nonempty subsets by taking the union of suffixes and removing the union of their strict prefixes. For each increase in coverage it independently selects maximal suffixes by sorting, constructs the fixed transition table and reproduces every selected bit. The counts address certainty on this family. The benchmark’s probability comparison for a single word at arbitrary memory remains separate.
