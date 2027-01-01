# Eight independent signs by choosing when to read

**2a · [Fixed waits](../README.md) · [Public rule](gaps.json) · [Signed receipts](long.json.gz) · [Replay](check.py)**

Observe the product Z of the four U signs on positive L. Let the laboratory choose how many more receipts from 7 observer 0 counts before the next reading. The laboratory may use the earlier Z signs alone. It keeps every starting mark, uses no extra random draw and never reads the phase. How long can the signs have the exact distribution of independent trials with positive probability $1/4$?

**Eight, and the error at nine has a sharp minimum.** All four longer releases give exactly these answers over the same 524,288 starting marks per release. Every binary string of length $j\le8$ with $k$ positives occurs $524288\cdot3^{j-k}/4^j$ times. At each of the 255 histories before these readings the next positive fraction is exactly $1/4$. At the ninth reading the total variation distance from the independent nine-sign distribution is $1/1024$, the best possible under this information restriction.

| Number read | Longest wait from the start, in additional receipts | All positive, observed | Independent count |
|---:|---:|---:|---:|
| 1 | 0 | 131,072 | 131,072 |
| 2 | 1 | 32,768 | 32,768 |
| 3 | 608 | 8,192 | 8,192 |
| 4 | 808 | 2,048 | 2,048 |
| 5 | 9,013 | 512 | 512 |
| 6 | 56,920 | 128 | 128 |
| 7 | 142,835 | 32 | 32 |
| 8 | 159,327 | 8 | 8 |
| 9 | 162,951 | 0 | 2 |

On the original tapes the same rule gives the complete independent distribution for the first four signs. This already separates it from **every fixed choice of four offsets**. With the longer deposit, eight consecutive positives predict a negative next reading. On that history the ninth reading uses just one more receipt.

## Protocol and evidence

Use the [same placements and decoder](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/README.md) on Level 2 and bounded Level 202, seed 1477, both priorities. Use the four U outlets on each detector copy and their first receipt masks. Read the first sign at each starting receipt from 513 through $512+524288$. Start a fresh comparison at each of these receipts. Write 1 for positive and 0 for negative. Look up the whole string so far in the rule. Its entry is the next positive number of arrivals from 7 to count. For example, wait one after either first sign, then 607 after 00 or 10 and 141 after 01 or 11. The next wait after 111 is three.

The longest original books allow 3,484 further arrivals after the last start. A separate follow-up keeps the same reference law and makes **one deposit of 1,760,000** at 7 instead of 1,340,000. The rule through eight signs was calculated from the published counter. The ninth step was added by the same search to minimize the error. The reader verifies the original four sources through the longest fourth reading and the four new sources through the longest ninth reading, using the actual continuation after the last start. The [native acquisition](acquire.py) compares both service traversals. The outlet table comes from the 192 paid detector releases. The check composes those responses with the source reports, using the same externally supplied laboratory conversion as the fixed experiment.

This is an ensemble of overlapping histories. No comparison receives the initial index as a decision input or conditions on the magnitude of an unreported wait. The chosen spacing is a deterministic function of signs already observed. Counting is uniform over the initial marks, with no thinning or rejection. The rule uses the availability of fresh detector copies and the ability to agree on a sign before selecting the next record. The books do not establish a real-time feedback channel fast enough for every such decision. An observer allowed the counter or additional source and timing information could predict more. The result concerns these signs and these readers only.

## Why nine cannot be exact

The original phase advances by 487,483 modulo $2^{19}$ at each receipt. The positive-L Z sign depends only on the residue modulo $M=2^{17}$, by the [two interval tests](../README.md). Starts differing only in the top two phase bits give the same sign. Inductively they choose the same wait and give identical complete histories at any depth. Thus every cell count over all starts is divisible by four, even when arbitrarily long waits are allowed under this counter rule.

Every ideal nine-sign count is $2\cdot3^{9-k}$, exactly halfway between consecutive multiples of four. The difference is at least two in each of 512 cells. Dividing the sum of absolute differences by twice the number of starts gives $512\cdot2/(2\cdot524288)=1/1024$. The replay attains the bound **in every cell**. A mixture of rules selected by additional independent randomness is outside the bound.

## Finding the waits

For design only, group the $M$ residues according to their observed signs so far. For each group $S$ try positive receipt gaps $g$ in increasing order. Translate its current residues by $487483g\bmod M$. Keep the first gap with exactly $|S|/4$ positives through the eighth reading. At the ninth, keep the first gap giving either nearest integer. Update each group's positions and split according to the new sign. Every search succeeds within one period. This greedy construction establishes feasibility. It need not minimize the total wait. The [designer](design.py) counts circular intervals by prefix sums over each parity. Its selection uses only integer arithmetic.

Run `python3 -IBS check.py` for the full archive comparison using the standard library. With NumPy, `python3 -IB design.py` regenerates all 511 rule entries and checks equality. With the native reference engine, `python3 -IB acquire.py` compares the longer books. The independent archive check only looks up decisions from earlier signs, with no search at replay time.
