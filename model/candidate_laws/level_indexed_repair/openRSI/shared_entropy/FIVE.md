# Five preparations reveal the entire grant order

**2a and 2b · OPH-15 and OW-26 calibration.** Four observers can identify every buyer in order if the same unknown grant word can be repeated from five starts. The original run and any three more can fail, even if the observers choose the next opening after reading the earlier books. The five-run experiment also changes the [entropy calculation](#what-the-choice-of-experiment-does-to-entropy).

Use [level-indexed repair v0.1](../../SPEC.md) on the [same reversed Level 2 aperture](README.md#what-the-observers-compare). The final law has not been found. Use only four signed books on each run. There is no ordered collector record and no timing comparison between disjoint payments. A controller must be able to replay the same anonymous word. This is a supplied preparation. The result is about order in that preparation. It gives no global clock.

[Proof and decoder](five.py) · [Ten native runs](five.json.gz) · [One earlier grant](ADVANCE.md)

## How to read the order

After warm-up run the word once. On four further copies first clear one, two, three or four extra grants at 0. Separate the known preparation entries at each home. In the order 0, 7, 33, 65 the starts and extra receipt costs are

| Extra grants | Next doors | Receipts during the extra grants |
|---:|---|---|
| 0 | 0000 | 0, 0, 0, 0 |
| 1 | 1010 | 0, 0, 1, 0 |
| 2 | 2110 | 0, 1, 1, 0 |
| 3 | 1121 | 1, 1, 2, 1 |
| 4 | 2221 | 1, 2, 2, 1 |

Each buyer has one possible route at each current opening. Compare the predicted issues and receipts on that route to the next unread entries at its participating homes. Do this on all five runs. Exactly one buyer passes. Mark those entries as read, advance the doors and repeat. This works at any length. No balance hypothesis enters the decoder.

**Why it works.** For two different proposed buyers, if their routes meet at any working home then at some common home the first signed entry differs. Either one path starts there and the other arrives, or two different senders enter there. The checker establishes this directly by comparing the first signed codes on the two routes for every opening and buyer pair. If instead their working homes are disjoint, both grants can be made in either order with identical books and identical subsequent doors.

There are 54 recurrent openings and six unordered pairs of buyers. The [commuting grant maps](ADVANCE.md#why-the-two-counts-work) transport each starting difference through any common prefix. In detail, choose a prefix reaching each start $t$ from 0000. Applying this prefix at $s$ defines $T_t(s)$. The checker verifies that each $T_t$ permutes the openings and commutes with each buyer. Thus when the original reaches $s$, the copy reaches $T_t(s)$.

For each of the 324 cases $(s,a,b)$ mark a start $t$ if the two routes are disjoint at $T_t(s)$. Intersect these lists of missed cases for the chosen starts. Exact enumeration with 0000 included gives

| Number of starts | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Fewest missed cases | 150 | 60 | 9 | 3 | 0 |

Exactly 130 sets of size five through 0000 miss no case, including the five above. Thus each wrong buyer conflicts with the true one somewhere on these five runs.

## Why four adaptive trials can still fail

Consider the 216-letter word `CONTROL` in [five.py](five.py). It visits each opening and buyer once, so even all 51 single-path frequencies in the original agree with the reference. It is a witness for every choice of four starts including 0000.

For each start the checker lists the adjacent positions of distinct buyers whose grants use disjoint working homes in that run. Over all $\binom{53}{3}$ choices of three additional starts the intersection with the original list always contains at least one position. Fewer starts or repeated starts can only leave more choices.

Run any deterministic adaptive strategy on this witness. Exchange a surviving pair. Both orders give the same four books in every queried trial and restore the same next doors. Hence the strategy makes the same choices, even though the words differ. The original path counts agree. Repeating the 216-letter word $k$ times and swapping in its first copy proves failure for every length $216k$. For a randomized strategy the same argument excludes a guarantee for every word and every setting of its coins.

**Native control.** The two tested words start $65,65,7$ and $65,7,65$ and agree from the fourth buyer onward. All books agree in the first four trials. In the fifth, at 65's second entry of the test with zero test receipts so far, one word gives an issue through door 2 and the other a receipt from 0. Both complete words are recovered before looking at the laboratory cuts or funding log.

## What the choice of experiment does to entropy

Count a distinct tuple of books once, requiring the three original tables to match. A fixed choice of five covering starts gives one tuple per admissible word, exactly. By the [count for equal grant orders](PROOF.md#equal-weight-per-grant-order), with $n$ a multiple of 216 the count lies between $4^n/(n+1)^{269}$ and $4^n$. Its exponential rate is $\ln4$ nats per letter of the repeated program.

With four or fewer starts the rate is strictly smaller. Fix the starts and use a missed case $(s,a,b)$ with $a<b$. Among words giving each tuple use the lexicographically least. It cannot contain $b,a$ at opening $s$, since exchanging these two grants preserves every book, including the original path counts.

From any opening one can reach $s$ within five letters. The checker finds this distance bound from 0000 and the permutations $T_t$ carry it to every start. Thus at each seven-letter block at least one continuation is forbidden, by first going to $s$, then buying $b,a$ and padding if necessary. The count is at most
$$
 4^n(1-4^{-7})^{\lfloor n/7\rfloor}.
$$
For an adaptive rule, group by the ordered list of starts actually used. Two words agreeing on all books at that list induce identical choices. The finite number of lists adds only a constant factor independent of $n$.

**Observable consequence.** Uniform weighting of the five-run tuples predicts that the second door at 33 on the specified five-issue route concentrates at half in the original run. Uniform weighting of distinct original histories alone instead favors a proportion between 50.700% and 50.705%. Both claims use the [same original tables and the finite bounds](PROOF.md). Equal weight on complete observations therefore depends on which comparisons are actually made. In a physical experiment the distribution for the first run cannot be selected merely by the reader's decision to request further copies. A source model must say which first-run histories occur and how the copies are related.

## Can both uniform prescriptions describe the same first run?

No, if later preparations leave the first sample unselected. Let $H$ be the original book tuple. Each $H$ has $m(H)$ compatible buyer words. The five-run map is injective, so uniform weight on its outputs gives $H$ probability proportional to $m(H)$. Uniform weight on first-run histories gives each one the same probability. The [three original native examples](PROOF.md#equal-weight-per-grant-order) already have unequal multiplicities. In particular the plus and minus histories have probability ratio $27/8$ under the joint prescription and one under the first prescription. This finite disagreement does not require a long-word limit.

There is a direct test that only uses the first books. At the [finite length](PROOF.md#bounds-on-the-maximizing-exit-frequencies) $n=10\,800\,000\,000\,000\,000$, take the event that more than 50.7% of the specified five-issue routes at 33 use door 1. It has probability greater than $1-e^{-100000}$ under uniform first histories and less than $e^{-100000}$ under uniform five-run tuples. The total variation distance between the two first-run laws is therefore greater than $1-2e^{-100000}$. This bound is mathematical. The native test uses 216 grants.

Given a fixed initial law $p(H)$, the largest joint entropy consistent with it is
$$
 H(p)+\sum_H p(H)\log m(H).
$$
Condition on the first tuple. There are exactly $m(H)$ joint continuations and the uniform conditional distribution uniquely attains the bound on each positive-mass fiber. This gives a consistent extension for *any* first law. The counting argument alone does not select it.

The rate here is per unknown grant letter. The comparison pays for five executions plus their prefixes. It gives no fixed-volume comparison between the two apparatuses, or entropy per unit of proper time.

Run `python3 -IBS five.py` here. Use `python3 -IB five.py --acquire` in the reference environment to repeat all ten native runs byte for byte.
