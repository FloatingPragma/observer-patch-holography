# An earlier payment at 33 predicts a later count at 7

**2a and 2b · OPH-15 and OW-26 calibration.** On [level-indexed repair v0.1](../../SPEC.md), the same grant order can be run from two different starts. One extra grant at 33 goes straight to the collector. Observer 7 receives nothing from it. Yet two totals on 7's later exit list give the exact number of second exits on a particular route to 33 in the original run. The final law has not been found.

The [earlier test](README.md) left three frequencies undetermined at fixed work. Here **insensitivity of one count difference per leaf to a single earlier grant is equivalent to exact balance of all 51 path frequencies**. This identifies a measurable condition on the preparation. It requires no entropy assumption. It also gives different predictions for [two proposed probability measures](#which-weighting-would-pass).

[Exact checker](advance.py) · [18 native acquisitions](advance.json.gz) · [Three tables and path reconstruction](README.md#what-the-observers-compare)

## What to compare

Use the reversed Level 2 aperture at seed 2026. Clear one grant at a time through 640 with one resident unit at each working home. Warm up at 7, 7, 33, 33, 65, 65. The next doors are 0000 in order 0, 7, 33, 65. Take a word of $216k$ subsequent grants and require that the original three tables match the reference. These count grants by buyer and numbered exit, issues by worker and buyer, and issues by worker and numbered exit. Work is counted with repeats.

On a separate preparation insert one grant at 33 after warm-up and **before** the word. Repeat exactly the same word. Alternatively insert two such grants. These initial issues at 33 go directly through its two collector doors. Retain them in its book and exclude them from the comparison window. No table in the changed trials needs to match.

Use the four original books of each trial, with each observer's own issue order and receipt clock. Each path starts at an issue funded by a grant and continues along directed tickets matched by sender, recipient and ordinal. End on a numbered exit. No ordered list at 640, clock conversion or cross-trial pairing of distant dates enters the counts.

On paths ending at **door 0 of 7**, let $B_n$ count grants starting at 65 and $W_n$ count all issues by 65 after $n$ inserted grants at 33. Then $X_n=W_n-B_n$ counts the issues at 65 funded by a receipt on those paths. The original five-issue route $7,0,65,0,33$ has $2k$ occurrences. The observers can predict

$$
\begin{aligned}
 \#\text{original door 1 at 33 on that route} &= X_1-k,\\
 \#\text{original door 0 at 33 on that route} &= X_2-k,\\
 X_0&=2k,\qquad X_1+X_2=4k .
\end{aligned}
$$

One changed preparation suffices. The second gives a check with the opposite sign. Compare the prediction with the original direct grants from 0 to 33, which the [two readers](README.md#what-the-observers-compare) recognize by ordinal. The number collected through door 1 on that direct route equals $X_1+4k$.

## Why the two counts work

Write $C$ for the leaf receiving the earlier grant, $I$ for its successor and $J$ for its predecessor in the payment cycle $33,7,65$ at 0. Count at the first collector door of $I$ and replace 65 by $J$ in $W,B$. A route below lists the issuing homes through the terminal issue.

Granting at a working home takes the opening to a new one. On the 54 recurrent openings these four maps are commuting permutations. The checker compares both orders for every pair at each opening. Thus an earlier grant can be moved past any initial part of the word **for the purpose of computing the next doors**. Earlier payments remain in their respective records. For 65 the first extra grant at 0000 visits 0. Clear the entire prefix, including every issue and receipt it causes, before starting the comparison.

For each of the 216 opening and buyer pairs, compare the ordinary path with its path when $n$ grants at $C$ have just cleared. The following is an exhaustive identity for the contribution to $X_n$, before assuming any matched tables. The contribution is one for the indicated original paths and zero otherwise.

| Earlier grants | Original route | Other original route | Collector door at $C$ for both |
|---|---|---|---|
| 1 | $I,0,J,0,C$ | $0,I,0,J,0,C$ | second |
| 2 | $I,0,J,0,C$ | $0,C,0,I,0,J,0,C$ | first |

The [finite check](advance.py) counts every issue at $J$ on a changed path ending at the specified door of $I$, then subtracts its starting grant if applicable. Commutation proves that summing the table works for any original word. No pairing of individual paths across the trials is needed. In particular every funding order compatible with the same original passive history gives the same $X_n$.

With the [original three tables fixed](PROOF.md#three-frequencies-left-free), each other route in the display occurs exactly $k$ times at its listed door. The five-issue counts are $k(1+t_C)$ and $k(1-t_C)$. Hence
$$
 X_1-X_0=k t_C,\qquad X_2-X_0=-k t_C.
$$

## Which weighting would pass?

The three $t_C$ are independent coordinates. The original path frequencies equal the reference $q$ precisely when $X_1=X_0$ for each $C$. More generally, for observed frequencies $w$ their total variation distance is
$$
 \frac12\sum_p|w_p-q_p|=\frac{1}{54k}\sum_C |X_1(C)-X_0(C)|.
$$
This follows from the eight unit entries of each disjoint change vector. It also gives a bound from measured tolerances on the three differences at exact original tables.

* **Equal grant orders** conditioned on the original tables give $(X_1-X_0)/k$ concentrating at zero as $k$ grows.
* **Equal shared histories** conditioned on those tables put each normalized difference strictly between 0.0140 and 0.0141 with probability tending to one. The second advance gives the opposite response.

Both statements follow from the [counting bounds](PROOF.md). Sample the original first, then use any funding order realizing it for the changed trial. Counting the changed trials afresh or requiring their tables to match as well would change the experiment.

If the three responses vanish in mean, the **mean** path frequencies equal $q$. That condition would still leave the probability distribution on complete histories undetermined. The finite implication isolates what an independent source must establish to select these frequencies.

## What the native controls show

Take two 216-grant traversals in sequence. In the first, reserve the purchases 65 then 7 together at opening 0010. Use each opening and buyer once. Either leave the pair in that order or exchange them. In the second traversal use [the reference, plus or minus program](README.md#two-controls-on-the-reference-law). Repeat the resulting 432-grant word twice per run. Test all six words with zero, one and two grants at 33 before the first repetition. Each repetition contributes 216 receipts at 0 and 108 at each leaf, with all 51 paths present. The following counts are per repetition.

| Second program | First pair | Original door 1 on five-issue route | $(B_1,W_1)$ | $(B_2,W_2)$ |
|---|---|---:|---:|---:|
| Reference | 65 then 7 | 2 | 6, 10 | 6, 10 |
| Reference | 7 then 65 | 2 | 5, 9 | 5, 9 |
| Plus | 65 then 7 | 3 | 6, 11 | 6, 9 |
| Plus | 7 then 65 | 3 | 5, 10 | 5, 8 |
| Minus | 65 then 7 | 1 | 6, 9 | 6, 11 |
| Minus | 7 then 65 | 1 | 5, 8 | 5, 10 |

The original $(B_0,W_0)$ is $(6,10)$ throughout. Exchanging the reserved pair preserves all four original books for each second program. After an earlier grant the two individual counts change together. Their difference still predicts the original reading. This illustrates the scope of the historical comparison. Changing the past preparation on a copy is a different test from continuing the original books.

## Why one table cell cannot replace the pair

Suppose the original three tables are given and one may read a single cell in any of the three tables after **one specified advance**, either one or two grants at 33. Each of the 64 possible cells admits two 864-grant programs with the same original tables, the same chosen cell, and different original door 1 counts on the five-issue route, four and five. All original paths occur. The claim concerns individual table cells. A reader allowed to report the difference itself needs only that one number.

The checker constructs a pair for each cell. Start from [the 216-grant reference and plus arms](exits.py). Their changed tables differ at nine cells for one advance and fourteen for two. The largest discrepancy is at most three. For each differing cell find two disjoint purchases that can be exchanged in the original run and that change this cell by one after the advance. Reserve that consecutive pair in a traversal of all 216 transitions. With and without the swap, the original books agree. Use enough copies to cancel the discrepancy and pad both programs to four traversals with a common reference. All traversals restore the doors, including after the advance by commutation. The checker recomputes the original and changed outcomes from the complete words.

The 128 pairs are finite constructions. The 18 runs above are separate native acquisitions. Replay both here with `python3 -IBS advance.py`. Reacquire the archive byte for byte with `python3 -IB advance.py --acquire` in the reference environment.
