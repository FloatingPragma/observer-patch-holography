# How long can two accounts agree at 33?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** Consider the 2,485 ways for worker 7 to skip two replacements before its last compulsory stop. Of these, 576 give observer 33 the same twelve trial frequencies, work matrix, contact volumes and one-trial entropy as D2. They give **144 different sequences** at 33. Every pair of return bits at every lag together can distinguish only 30 classes. Three replies within **37 turns** suffice to distinguish all 144 using the family of counts below. Even the entire distribution of 36 consecutive turns can miss the difference.

[New records](history.gz) · [Native run and exact checks](history.py) · [Local funding and period proof](CALLS.md) · [One-step test](NEXT.md) · [Law](../../../../SPEC.md)

## A forecast that survived the controls

Continue the [seventeen-worker opening](CALLS.md#local-decisions-and-the-comparison-at-33), Level 2 seed 1492 with 14 million at 58, after settlement. Start each trial at 33 with one unit. As in D2 the laboratory replaces specified collections at 1, 37 and 7, one unit at a time until the first uncompensated collection. Change **only** 7's list. It counts collector issues on its own book. In each 72 skip $(a,b,72)$ with $1\le a<b\le71$. Leave all other choices fixed. Each turn at 33 is three issues to 96, 38 and 0, in order, possibly crossing trial boundaries. The three bits $A_t,B_t,C_t$ record whether each call returns, with $t$ starting at zero. A receipt before the next issue means a return. There is no shared duration.

Using the old doors we chose $(1,33,72)$ and $(1,39,72)$ to give the longest ambiguity. We predicted the following readings before acquiring either continuation.

| Reading | Skip 33 | Skip 39 |
|---|---:|---:|
| First 39 answers from 0 | identical | identical |
| Answer 40 from 0 | loss | return |
| Both $C_t,C_{t+36}$ return, per 81 turns | 17 | 17 |
| All $A_t,C_t,C_{t+36}$ return, per 3,321 turns | 277 | 270 |

Each new book of 33 covers 2,112 issues after settlement. The two receipt priorities and both traversals passed. The first difference was read directly. We checked all seventeen books, including the local offers and closure at the measured branch periods 123, 703 and 81. Cyclic counts follow by [branch recurrence](CALLS.md#what-was-run-and-what-follows-exactly), with room to continue recording. The last line counts one joint period of the two relevant branches. The full period repeats that count 703 times. The other schedules below are deductions from the same opening.

There are two questions about the clock origin. With the start marked, call 40 is the first difference on 33's actual book. For the frequency comparison give **each turn** one vote in a full cycle, retaining the three door labels and ignoring the start. This differs from one vote per failed call in the twelve trial frequencies. No turn is chosen by a hidden phase or a clock outside 33.

## Which schedules pass the twelve trial tests?

Worker 0 starts at its door to 33 and cycles through 33, 7 and the collector. Worker 7 starts at 0 and next uses two collector doors. A return from 0 followed by a call through 7 that comes back to 0 gives `10`. The second bit is zero because 0 then pays the collector. A stop at 7 instead gives `100`, since 0 still owes its own collector issue on the next call. Continuing the two collector issues at 7 resumes at the interrupted position. Thus for each $k=1,\ldots,36$ append `10` followed by one `100` per stop in the pair $(2k-1,2k)$. This includes two stops in a pair and the final stop at 72. At the end both local doors and 7's counter have returned. There are 39 returns in 81 calls.

Let $c_i$ count returns of $C$ at $t=i\bmod 3$. The analogous counts of $A$ are $(18,19,11)$. Conditional on the turn residue the three positions are independent under cycle counting by the Chinese remainder theorem on 41, 703 and 27. The twelve frequencies agree with D2 if $c_i=13$ for every $i$, since then the present and previous $C$ have equal conditional means in every residue. Conversely the reports ending at 0 with a return from 96 give the frequency of $(1-C_t)A_t$ after multiplication by trials per turn. Those ending at 96 with a return from 0 give $(1-A_t)C_{t-1}$. The missing factor is fixed by the three marginal loss rates. Matching both requires
$$
 \sum_i c_i=39,\qquad
 \sum_i a_i c_i=\sum_i a_i c_{i-1}=48\cdot13,\qquad
 (a_0,a_1,a_2)=(18,19,11).
$$
These equations have the unique solution $(13,13,13)$.

For a direct count let $D_t=1-C_t-C_{t-1}$. Returns are isolated, so this is the indicator of two consecutive losses. Its three ones are at **one-based** positions $2h_j+3j$ for $h_j=\lceil k_j/2\rceil$, where $(k_1,k_2,k_3)=(a,b,72)$. Summing $D$ by residue gives $27-c_i-c_{i-1}$. Hence the required balance is equivalent to the three $h_j$ having distinct residues. Since $h_3=36$, choose one pair numbered 1 modulo 3 and one numbered 2 modulo 3. There are $12^2=144$ possibilities and four choices of actual stops for each. The positions of the three double losses recover the two pair numbers, and every such choice gives the same work rates by [turn balance](ADVANCE.md). The four variants of a word are equivalent for 33's replies. Worker 7 can still distinguish their offer records.

## The shortest sufficient window

For each lag $\ell=1,\ldots,36$ count the following three events, all on 33's own book.

* $C_t=C_{t+\ell}=1$.
* Both return and $A_t=1$.
* Both return and $A_{t+1}=1$.

If $p_i$ is the number of first events in residue $i$ per 81 turns, these counts are $\sum p_i$ per 81 and $\sum a_i p_i,\sum a_{i+1}p_i$ per 3,321. This is the same invertible comparison as above. For the example at lag 36, $p$ is $(6,6,5)$ versus $(5,6,6)$. The second event alone separates them.

The exact finite check generates the 144 words by the two pair numbers, counts these three events for each lag and groups identical lists. Through lag 35 it finds 141 classes and through lag 36 it finds 144. Keeping just ordinary pairs through lag 40 gives 30. This covers every lag by cyclic reflection of the 81-bit autocorrelation. Cross-branch pairs cannot add information because $B$ has coprime period and $C$ is balanced against all shifts of $A$. Its own means fix the other binary pair outcomes.

For the lower bound the replay counts the 81 circular substrings of $C$ of length 36, keeping the start residue with each substring. **The two examples have identical multisets.** Given that residue, complete substrings of the other two words are sampled independently of this substring and each other. Thus every joint 36-turn window has the same frequency, even with the start residue retained. Their unconditioned pair counts also agree at every lag. The three-reply difference proves sharpness for these turn windows.

The [conditional entropy argument](DIRECT.md) from A2 to D2 uses the same twelve frequencies and five work comparisons throughout these 144 possibilities. If its physical premises transfer to each preparation, it selects the same angle for every one. Even this additional selection cannot fix the three-reply forecast.

The result is specific to the family of local grants and to the return readings. It gives a finite test of equivalence for these records. It does not select a schedule, assign a proper time, or show that the work volume is a spatial volume. The [independent transfer test](CROSS.md) measures another response to the same preparations.

Run `python3 -IBS history.py` here. In the model environment `python3 -IB history.py --acquire` repeats both traversals under both priorities and checks every uncompressed byte.
