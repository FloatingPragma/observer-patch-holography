# Two orders hidden from both receivers on one pulse

**2a and 2b · OW-26 and OW-27.** Observer 5170 has six new receipts. How many new receipts did 4720 record strictly between the first two? On one release the answer is **three**, on another **zero**. Neither observer can tell from its own entire sequence of postings and deliveries, even retaining reports it discarded. Unlike the [two-pulse test](REVERSALS.md), each comparison here fits inside one isolated pulse. There is no waiting time between episodes to adjust.

[Measurements](nested_gaps.json.gz) · [Native acquisition](acquire_nested_gaps.py) · [Exact reader](nested_gaps.py) · [A one-bit test](ONE_VOTE.md) · [An independent timing comparison](COMMON_RATES.md)

## Which records agree?

Use the bounded Level 202 [joint preparation](RADIAL.md#the-two-source-control), opening 1477, placement zero, stock one. Clear 8,192 additional units at each of 732 and 2124 together. On separate copies choose a single worker other than A = 5170 and B = 4720 and release one unit there. Every receipt except collection has one successor issue. Match payer, recipient and directed contact number. The funded issue starts at position zero. Later positions count transfers to the indicated recipients. They establish the order, without assigning a duration.

Keep exactly the releases on which A's new payers are 5401, 4947, 4945 twice in succession and B's are 4509, 4505, 4941 twice in succession. This retrospective filter selects 28 of the 6,424 possibilities. Local credits run from 215 to 221 at A and 329 to 335 at B. Each receives and issues six times. The full signed journals agree across releases at each fixed priority. Native service gives the same paths and matches for both priorities and traversals.

Check also the sender's mask, both reporter marks and all ten page values at **every** delivery to either station, before any discard. Nineteen releases agree with 5873 on this entire comparison. All twelve deliveries have mask 31 and marks (2196,1876). Page matching is by recipient and ordinal. Earlier deliveries agree by the identical preparation. The measured history here includes neither a remote launch label nor observations between postings from a separately supplied instrument.

| Release | A receipt positions, first two | B receipts between them | First payer at 4509 | First payer at 4945 | Merged order |
|---:|---|---:|---:|---:|---|
| 5873 | 7, 45 | 3 | 4724 | 5166 | X = ABBBAAABBBAA |
| 3142 | 50, 56 | 0 | 4724 | 5170 | Y = BBAAABBBAAAB |

**Control.** On an earlier choice of receivers 1754 and 1756, grants at 1891 and 1627 give equal signed histories with five receipts each. Yet at the first delivery to 1756 from 1891 the marks are (2189,1871) versus (2195,1876). The other nine deliveries agree. Equal postings alone would have overstated the match.

## Two other observers can predict the order

The first new payers at 4509 and 4945 suffice on the 28. Predict X exactly when the former names 4724 and the latter names someone other than 5170.

| At 4509 | At 4945 | Order | All payer matches | Including delivery match |
|---:|---:|:---:|---:|---:|
| 4724 | 5166 | X | 3 | 3 |
| 4724 | 4724 | X | 2 | 2 |
| 4724 | 5170 | Y | 12 | 10 |
| 4298 | 4724 | Y | 11 | 4 |

Either report alone leaves both possibilities for some releases. More generally, take any one of the 25 workers receiving on all 28 releases and never funded by the extra unit. Even its entire new payer prefix up to any one fixed receipt present in every case leaves a collision. The stopping rule matters. After clearance, either 5172 or 5403 can classify using its complete payer list including length.

This is a comparison of books. On 3142 the first new receipt at 4945 is the payment made by 5170 immediately **after** A's second receipt. On 5873 that witness already received at position 34. A pays 4945 on both copies at the same point of its own record. The extra distinction is unavailable in A's input when it acts.

## A constant relative rate fails even if chosen afresh

Write $a_i,b_i$ for positive durations between consecutive new receipts at A and B. First require that identical whole local histories give the same gaps across the two releases. Let $x_i$ and $y_i$ be the lengths of A's gaps expressed in B's time on X and Y. Allow separate strictly increasing translations with arbitrary origins. Reading the six strict containments gives

$$
\begin{array}{lll}
 X:\ x_1>b_1+b_2,&x_2+x_3<b_3,&x_4>b_4+b_5,\\
 Y:\ y_1+y_2<b_2,&y_3>b_3+b_4,&y_4+y_5<b_5 .
\end{array}
$$

Thus $x_1>y_1$, $x_3<y_3$, $x_4>y_4$. The difference of the mean rates on the aligned A intervals changes sign twice. One constant rate per release is impossible. With continuously differentiable translations the derivative of their difference has at least two zeros by the mean value and intermediate value theorems.

For a unit per local receipt there is a sharp cost even within either release. One translated gap exceeds two and another is less than one half. The largest mean rate divided by the smallest exceeds four. On X place B at dates 0 through 5 and A at

$$
 (-e,2+e,5/2,3-e,5+e,11/2+e),\quad 0<e<1/2 .
$$

Interpolate linearly. The ratio tends to four as $e$ decreases to zero. Reverse chronology and exchange the stations for Y. Inverting the translation preserves this ratio for the piecewise slopes. Both orders admit increasing comparisons.

## Random clocks still require a changed reading

Drop repeatability. On each trial allow arbitrary correlated positive random gaps and a fresh positive affine rate $r$ converting A to B units. Substitute $ra_i$ in the appropriate row above. It follows for the **local** ratios

$$
 S=\frac{a_1+a_4}{a_1+a_3+a_4},\qquad
 T=\frac{b_2+b_5}{b_2+b_3+b_5}
$$

that $S>T$ on X and $S<T$ on Y. For example on X the scaled numerator of S exceeds the numerator of T and $ra_3<b_3$. The opposite inequalities hold on Y. Consequently

$$
 \operatorname{TV}(S_X,S_Y)+\operatorname{TV}(T_X,T_Y)
 \ \ge\ \mathbb E_X(S-T)+\mathbb E_Y(T-S)>0 .
$$

Each expectation uses only bounded local readings. The two trials need no joint probability space. Even correlations that change with the launch cannot keep both local marginal distributions fixed. A private rule with the same input history and the same distribution of local randomness would keep them fixed. This excludes such a rule under affine comparison, including rules with unlimited memory. Choose the releases independently of any private randomness, without selecting trials by their timing results.

With a stable local transition, unwrapped phase advances within a trial could replace durations in these ratios. [One vote](ONE_VOTE.md) gives a sharp guarantee with bounded gap contrast. [Counting nearby receipts](COMMON_RATES.md) yields a different test needing only a binary transition outcome. Neither a stationary comparison nor a transition sensitive to these waits follows from receipt order. No gravitational rate has been inferred.

Run **python3 -IBS nested_gaps.py** for the archive, filter, orders and bounds. Run **python3 -IB acquire_nested_gaps.py** in the model environment to regenerate and compare the journals and payloads.
