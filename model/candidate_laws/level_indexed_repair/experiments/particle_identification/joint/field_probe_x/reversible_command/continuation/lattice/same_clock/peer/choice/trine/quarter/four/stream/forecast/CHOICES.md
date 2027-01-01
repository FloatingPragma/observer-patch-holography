# All 81 public questions on one source

**2a and 2b · On positive L ask all four readers to take U.** At the first mark keep whether A and D agree. At the next mark keep whether the product is positive. Both happen on **65,536** starts. None of these starts gives a positive product on the third mark. A fresh trial would give **16,384**. The discrepancy appears with one fixed question, no private books and no change in preparation.

This laboratory decoder repairs the [earlier two-trial failure](WINDOW.md#a-two-trial-control). We can prove what **any** common decoder of this source can and cannot achieve, including ones that avoid this particular third-trial discrepancy.

[Plan](CHOICES_PLAN.md) · [Exact identities and replay](choices.py) · [Source](../README.md) · [Paid detector](../../README.md)

## What it means to look fresh

Start the readers at any of 524,288 consecutive receipts from 7 at observer 0, beginning at 513. Count each start once. The [four books](../books.json.gz) supply actual continuations, on Level 2 and bounded 202 with both priorities. On each trial the same source supplies a word before the experimenter selects one of ten signed sharp preparations. Use the [fixed writer recipe](../detector.py) on separate detector copies. The word sequence is independent of the questions, preparations and detector replies.

A, B, C and D can each choose U, V or V′. On the width-five detector, A and D read U at 32676865 and 32671745 respectively. Each setting uses first receipts. A fresh law gives the original one-trial distribution conditional on every earlier retained answer. Choices may change between trials. Keep the following comparisons distinct.

| Records available across the window | Longest exact agreement | Exclusion at the next length |
|---|---:|---|
| All four signs, any of 81 settings | **2** | No common word rule passes every public triple on Z+ and N+ |
| Four-sign product, any of 81 settings | **3** | Even L+ alone rules out four |
| Product, 21 settings with even numbers of V and V′ separately | **6** | The sevenfold M count on L+ would be 78,125/4 |

One decoding attains all three limits. In the second row D can also keep its own sign through all three trials. The first row is the appropriate comparison when all four observers can share their full outlet records. These limits assume no information from outside the window. Observers with source records can know more.

## Why no other common word rule can do better

Use the low eight bits $w$ of the input. The ninth bit is unused for a fixed signed choice. For each preparation and public question, take the product of all or some selected signs. Each such reading is a known function of $w$ by the [paid response table](../../read.py). Two integer functions have exact expressions as linear combinations of those readings.

| Function | Value, zero elsewhere | Allowed readings for its expression | Fresh mean |
|---|---|---|---:|
| $F$ | +1 at 0 and 64, −1 at 160 | Products of subsets, Z+ or N+ | 1/256 |
| $G$ | 1 if $\lfloor w/32\rfloor=1$ and bits 1 and 2 are both zero | Products of all four, L+ only | 1/32 |

The [certificate](choices.py) constructs the coefficients by rational elimination. Each sign product is a function of the three high bits times a parity of the five low bits. Expand the condition that selected low bits vanish by averaging all their signed parities. For each parity solve for the eight high-bit values using the available readings. Finally check the 106-term and 17-term expressions directly on **all 256 words**. The identities also fix the means for any decoder matching the public one-trial laws.

For example, if every three-trial public sequence had the fresh law, expanding $F_1 F_2 F_3$ gives a linear combination of three-trial correlations. Each would factor. Each term can be checked on its own choice of preparations and questions. The common word sequence lets us sum those separate tables. There is no joint observation of incompatible choices. The resulting sum across starts would be $524288/256^3=1/32$, yet each start contributes an integer. Four products similarly require the sum of $G_1 G_2 G_3 G_4$ to be $524288/32^4=1/2$. In general $n$ exact fresh trials require a start count divisible by $256^n$ or $32^n$ respectively under these hypotheses. [The even-setting bound](WINDOW.md) uses a single positive M product.

## A decoder that reaches the bounds

Use the [same binary cycle](WINDOW.md#construction-and-proof) with a three-place advance per mark. If $b_j$ is bit $j$ from the current position, give the writer

* $b_0,b_1,b_2$ for coin, side and spare,
* $b_9,b_{10},b_{11}$ for $r,p,q$,
* $b_6\oplus b_4,b_{15}$ for the two orientation bits,
* $b_8\oplus b_{13}$ for the unused pole bit.

The checker finds every ordered pair of nine-bit words twice. This suffices for the first row. All four-sign products and D's sign depend only on the first two groups of three bits. Over three successive trials these occupy all positions 0 through 17 exactly once. For the even settings only the first group enters the product, giving six successive triples. Every 18-bit block occurs twice.

**Controls on all four books.** The VUUU positive then Z positive count returns to 65,536. The three-trial signed sum of $F$ is −5, the four-trial sum of $G$ is zero, and M is positive seven times consecutively on 21,287 starts. There are simpler controls for this decoder.

* A and D agree on U exactly when $b_6=b_4$. Positive Z requires coin 1 and side 0. Two following positives would require $b_4=0$ and $b_6=1$. This explains the opening observation.
* The VUUU product bit on L+ is $p=b_{10}$. A negative answer excludes Z positive three marks later since that trial’s side bit is $b_{10}$. The count is zero against 65,536.

Run `python3 -IBS choices.py` here. The source and detector are still joined by a laboratory rule. The exclusion concerns exact distributions on uniformly counted starts, with the stated recipe and no feedback. It leaves open other preparations, feedback, approximate agreement and physical sources with different histories.
