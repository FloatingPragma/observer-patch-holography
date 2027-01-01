# Which return times identify the entropy slope?

**2a and 2b · OPH-15 and OW-26.** Keep the [three reverse questions](TIMED.md#a-single-reverse-question-prices-both-changes) together. Even the joint distribution of **every** interval on the leaves' return lists for one round can stay fixed while the entropy rate at 33 and 7 changes. Four changes of probability suffice, the minimum on this menu. An extra comparison with the first door at 0 detects this change. Keeping that door with six interval counts suffices for every first variation on the menu.

[Exact replay](phase.py) · [Continuous banks](rounds.json.gz) · [How the endpoints match tickets](REVERSE_CLOCK.md#which-intervals)

[Recovering finite changes](INVERT.md) uses the same reports with sufficient positive frequencies. [Consecutive reports](RESOLVE.md) also identify unknown weights of the openings.

## A four-cell change

Use the [same continuing rounds](ROUNDS.md#where-a-round-ends) with the 54 openings equally represented. At each opening draw the six programs independently over time, initially with equal probabilities. Add these amounts to the **joint** probabilities of opening and program, keeping $|v|<1/324$. Thus conditional changes are 54 times as large.

| Opening | Program | Buyer | Change | Missing order bit $M$ |
|---|---|---:|---:|---:|
| 0110 | Late | 33 | $+v$ | 0 |
| 0110 | Late | 7 | $-v$ | 0 |
| 2112 | Early | 33 | $-v$ | 0 |
| 2112 | Early | 7 | $+v$ | 1 |

At 2112 the first grant to 0 pays 65, which collects and leaves the opening 0110. Move this path to the end of the round and obtain the corresponding late program at 0110. Hence the transfer keeps all 87 numbered path counts by buyer, the full directed work table, the work volume $1/18$ and all round periods. Even the pooled distribution of the two complete inside books for **one round** agrees, since the rotated path touches neither 33 nor 7.

The rate concerns a continuing run at a fixed opening. At 0110, 0 can reach the buyer of the round before its three purchases finish in the early order for either buyer. At 2112, if 7 buys, 65 and 33 both collect before the first payment reaches 7. The three purchases at 7 finish before that payment in either order. Thus only the last row in the table misses the order. The [exterior count](ROUNDS.md#the-ceiling-at-every-length) gives
$$
 \Delta S=-v\ln2-D
$$
for inside entropy in nats per round. Here $D$ is the mean over openings of the relative entropy of the conditional inside distribution from the fair one. Omitting the opening from a run changes its total entropy by at most $\ln54$ and leaves the rate unchanged.

**Why four cells?** At each opening $M$ depends only on the buyer. Holding buyer frequencies fixed separately at every opening forces the slope to vanish. Otherwise the changes in the table of opening by buyer sum to zero in each row by preparation and each column by the 87 path constraints. A nonzero table needs at least four cells.

## Which clocks miss it?

Read [all four interval counts](REVERSE_CLOCK.md#which-intervals) on each question from a leaf to 0. Keep the three lists jointly, retaining leaf names and question order. For the four changed programs every reply to a leaf arrives within that round. Moving the collector path leaves these lists unchanged at a given buyer. It occurs before all these intervals or after them. The replay checks every possible continuation. At both affected openings even the other programs' lists are independent of the following program. Thus the entire pooled one-round law is fixed. In particular the first waits at 0 in order 33, 7, 65 are $(0,0,2)$ when 33 buys either changed program and $(1,0,2)$ when 7 does.

On the other side, the pooled law of a **single** return initiated by 0 stays fixed too, even with the launch sender and both signed segments retained as in [the timing test](TIMED.md#a-launch-condition-changes-the-timing-test). Both longer readings $U,V$ there stay fixed. This last check uses the actual adjacent-round probabilities including the quadratic terms. It does not assert equality of whole sequences.

**One extra comparison.** Let $E$ mean that 0 records no further receipt before answering its first question from 33. Keep one more bit, whether 0 first paid 33 in that round. Their joint yes probability changes from $252/1944$ to $252/1944+v$. Alternatively, omit the opening label and keep $E$ in two consecutive rounds. The frequency of two yes answers changes by
$$
 -v/3+108v^2 .
$$
Indeed at 0110 and 2112, respectively, $E$ depends only on the current program and has probabilities $1/6+54v$ and $2/6-54v$. Square each probability and weight its difference from the reference square by $1/54$. The other openings are unchanged.

## Two sufficient measurements for the whole menu

Keep the opening weights fixed. Vary the six conditional probabilities at each opening in any differentiable way about the fair independent draws. These conclusions are local to that probability model.

1. **If the opening is known**, keep it jointly with the three first waits at 0, plus the 51 pooled numbered path means. Every change preserving these readings to first order has zero entropy slope.
2. **With only the first door at 0**, take each leaf's first question and count signed entries at each endpoint from the start of its interval, excluding the start and including the end. Keep the six counts jointly with the first door. This pooled law determines all 270 independent probability derivatives, even without path means.

For the finite proof use five program changes against the sixth at each of 54 openings. For an observed report $f(s,a,b)$ of opening $s$ and consecutive programs $a,b$, the derivative column for changing $a$ against $a_0$ is proportional to
$$
 \sum_b \left(e_{f(s,a,b)}+e_{f(s,b,a)}-e_{f(s,a_0,b)}-e_{f(s,b,a_0)}\right).
$$
Here $e$ puts one count in the specified bin. Direct differences give the columns for path counts and $M$. Exact rational elimination gives rank 200 in the first comparison, unchanged on adding the mean of $M$. This proves the first statement because the entropy slope is $-\ln2$ times the derivative of that mean. In the second comparison the 420 reports give rank 270.

The six counts also give a check within a single continuing bank. At fixed opening they determine the program of the current round exactly, even if a question closes in the next round. Dropping any one of the six leaves some cases with different $M$ at the same opening. For every opening at least six of its 36 program pairs give a report, including the first door, which identifies that opening among all 54. With fair independent draws, the probability that no such report has appeared after $m$ disjoint pairs is at most $(5/6)^m$. Once identified, the opening can be applied retrospectively to all completed reports.

Run `python3 -IBS phase.py` here. The checks join measured round segments at their repeatable cuts. The allowed programs and probability model are supplied. The result identifies information carried by interval counts. It does not convert those counts into a proper area or elapsed time.
