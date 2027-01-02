# What does P learn by keeping both receipts?

**2a · PC-005056 and OW-03.** At the two [eighteenth-grant releases](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/eighteen/README.md), P checks whether S and F paid during each of 48 successive intakes containing a receipt from H. Keeping both readings gives a stronger exclusion than the binary test below. An autonomous classical predictor with six states or fewer has probability at most **1/4,096** of emitting the specified 48 pairs on either placement. Even seven states give at most **1/64**. A cycle of eight suffices for certainty.

## Same trials, three readings

Take the Level 202 width-five opening in the experiment, with F receiving two units after each of its intakes 2, 5, …, 53. P counts its own receipts from H, from 57 through 104 inclusive. The first subsequent issue closes the intake. In each column the displayed word repeats six times. Write $2S+F$ for the two payment bits together.

| P | H | S alone | F alone | Pair code |
|---:|---:|---|---|---|
| 662994 | 662999 | 10010100 | 10111011 | 30131211 |
| 1728332 | 1728345 | 01001010 | 11011101 | 13013121 |

The forecast from the earlier releases kept the free S answers and advanced F by two contacts. It predicted both full records. The [replay](records.py) repeats that forecast, reads the two new signed books and checks the counts independently of the pair code. The probability comparisons here are a subsequent analysis of those fixed words.

Allow the predictor to start each placement in any distribution, even one chosen after learning the phase and the applied grants. It gets a single repeated request, uses the same emission and transition rule each time, and has no further inputs. The answers at earlier requests can condition its internal distribution. A rule consulting a new outside record on every request is outside this comparison. Every bound is per specified word, with no multiplication across placements.

* **F alone.** The four-position cycles 1011 and 1101 work. Five states suffice.
* **S alone.** Skip six readings at the first P and seven at the second. Each remainder begins with five copies of 00100101, a word of deterministic complexity six. By the [five-state theorem](README.md) the probability of the full S record with at most five states is at most $(4/11)^5=1024/161051$.
* **S and F together.** In either eight-symbol block, take the first seven starting positions. For any two $i<j$, their suffixes disagree at some offset $r<j-i$ within the block. If both suffix probabilities attain their respective maxima at the same state, the earlier one is at most $M_j(1-M_j)\le1/4$ by the [first-difference argument](../four_states/README.md#who-owns-each-suffix). That argument uses disjoint prefixes and applies to the four-symbol alphabet. Success above $1/4$ therefore needs seven different maximizing states. With at most six, six disjoint blocks give at most $4^{-6}$.
* **Seven states.** Take the nine-symbol word 130131211 and its first eight starting positions. The same disagreement test holds on every pair. With offsets counted from zero in the 48 readings, the word starts at 7, 23 and 39 on the first placement and 0, 16 and 32 on the second. Three disjoint blocks give at most $4^{-3}$.

Multiplication over disjoint blocks uses conditioning. After any matched history of positive probability, the next block starts in some distribution on the same states, to which the corresponding ceiling applies. There is no independence assumption.

## Allowing phase calibration

On the [earlier 64-answer S windows](../four_states/RECORDS.md), seven S answers identify the phase among all eight rotations of 10010100. Let the remaining 57 start at rotation $i$, numbered from zero. Skip $(4-i)\bmod 8$ letters. The next 50 are 0100100101 followed by five copies of 00100101. Their deterministic complexities are eight and six respectively. Thus a five-state predictor has conditional probability at most $(4/11)^6=4096/1771561$ of supplying all 57 remaining answers at any phase. This extends the memory range of the earlier four-state comparison.

These limits concern a homogeneous source of the given size. They neither exclude larger classical clocks nor establish a quantum field or a free particle with a fixed physical frequency. Directly comparing both payers on the same intake is what allows the seven-state test. Run `python3 -IBS records.py` here.
