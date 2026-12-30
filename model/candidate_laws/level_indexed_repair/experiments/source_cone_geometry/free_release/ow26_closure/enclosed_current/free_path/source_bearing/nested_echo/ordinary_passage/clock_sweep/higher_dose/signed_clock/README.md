# A common timing rule for two observers and one signal link

Observer 35 and observer 18 each keep a book with six kinds of entries. Three record payments through their outgoing doors. Three record arrivals through their incoming doors. At each arrival they add up the weights of all entries so far and read a local dial. An outgoing signal between these two observers is dated from the recipient's later reading and a candidate travel duration. The two observers choose the relative origin of their books on each repeat. All matched signals must respect the causal order recorded by every observer they visited.

This describes a possible readout of a settled history. The reference law also specifies the modular pointer that advances once per credit. A paying observer may make several outgoing entries before its next modular tick.

| Clock calibration | What the books say |
| --- | --- |
| Give one selected outgoing door at 35 and one selected incoming door at 18 weight six, and all other operations weight one | Assigning one unit per direction fits all 126 training exposures. With the weights and the two signal durations frozen, 57 of 63 three-unit purchases and 58 of 63 four-unit purchases pass. [Prediction](PLAN.md) · [Receipts and verifier](read.py) |
| Give the signed sends themselves dates from that same local dial | Two one-unit experiments already exclude *all* choices of strictly positive weights on the twelve local operations when both directions have constant travel times. Six positive weights would have to sum to zero. [Two-book proof](../issue_clock.py) |
| Change just two weights after the first held test | At 35 the six weights become $(1,1,9/2,5/2,1,1)$. Those at 18 remain $(1,1,1,1,1,6)$. This fits all 252 source-96 records in the domain used to select it. Every common round-trip transit strictly between zero and three units is feasible there. [Exact projection](ranges.py) · [Results at eight other source strengths](source_transfer/README.md) |

On two of the four-unit purchases, observer 18 sends twice within a measured span of 23 units on the first calibration. Observer 35 receives the same two payments 25 units apart. That forces the second trip from 18 to 35 to last more than two units longer than the first under the proposed clock. This control changes the pilot purchase on the same source preparation. The change alone cannot identify gravitational time dilation.

Across all positive operation weights compatible with the 252 source-96 books, the round-trip time lies strictly below the last measured gap at 35 on the reference flight. Every fraction between zero and one is possible. On these same books the last gap could be shorter or longer than the preceding one. Changing the source produced the additional comparisons that decide their order under the common-clock and constant-travel assumptions. [Exact interval at source 96](ranges.py) · [Cross-source proof](source_transfer/gap_order.py)

Observer 388 first enters the measured flight region at these larger purchases. One- and two-unit bids on a separate copy of the same native opening determine its initial work inventory. The signed receipt pairs, complete causal order and all local balances check on 17,844 transfers at the two held doses. [Independent inventory measurement](survey.py)

For the clock-only control and the increase in travel time that follows when receipt spans transfer, see the [ordinary clock sweep](../../README.md). All times here are in the proposed observers' common conversion. Independent emission timing and a physical conversion to light distance remain open.
