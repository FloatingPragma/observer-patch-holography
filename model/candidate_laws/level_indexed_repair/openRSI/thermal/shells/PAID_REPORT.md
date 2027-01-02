# Which clock comparison is missing from the signed book?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 3 has exactly the same 156,832 signed postings and the same local grant cuts on two trials. The proposed stationary fit needs different durations. **10 can actually send the missing distinction to 3 after clearance.** This makes the required duration ratio reconstructible. Using [the carried count](THREE_REPLIES.md) allows a choice during the first purchase with no extra grant. An independent measurement of that duration ratio remains open.

[First prediction](MODULAR_PLAN.md) · [Second prediction](TRANSFER_PLAN.md) · [Report prediction](REPORT_PLAN.md) · [Native collection](acquire_modular.py) · [Replay](modular_source.py) · [Report and balance checks](paid_report.py)

## Three observers keep their own funding fixed

Use the [complete-turn preparation](CYCLES.md) with command, shift and route zero, thresholds 113 and 118. Clear after each of 104 identical purchases, without resetting the books. At 3 keep 520 units per purchase. Give 19 and 40 none. Change only how the remaining 520 are distributed. Compare within each priority.

| Trial | Grants to 10, 8, 21, 38, 23 | Receipts at 19 | At 40 | At 3 | Required weight at 3 |
|---|---|---:|---:|---:|---:|
| Balance | 520, 0, 0, 0, 0 | 156 | 156 | 494 | 494 |
| A | 463, 48, 0, 7, 2 | 177 | 150 | 494 | 3989/8 |
| B | 472, 39, 8, 0, 1 | 174 | 150 | 494 | 496 |
| C | 400, 97, 0, 0, 23 | 198 | 150 | 494 | 517 |
| D | 406, 96, 0, 14, 4 | 198 | 144 | 494 | 2013/4 |

Each count is per purchase. The last column is inferred below. In [A and B](modular_source.json.gz), 8 and 10 each hear 338 payments from 3, with 145 and 150 other receipts respectively. These four incoming counts cannot predict 19. Counting what 8 **sends** to 3 gives the answer. The first different posting at 3 is 169 or 170 according to priority. The payment sequence at 40 stays identical, but the carried mark differs at receipt 3.

In [C and D](rate_transfer.json.gz) even the full payment sequence at 3 agrees. The two end observers first see a different opposite mark on receipts 9 and 7 respectively. Observer 10 can predict both totals independently. It hears $P$ payments from 3 and $R$ from 23, and pays $E$ to 3. On complete turns, 3 issues $3P$ times. Subtract its known grants and E to get 8's payments to 3. This equals 19's receipt count L. Similarly R equals 40's. The two predictions hold on all 13 blocks per priority, including the nine original splits. The preparation value for grants at 3 enters only this single-observer inference.

## One actual reply

After C or D, 10 asks whether R exceeds $147\times104$. The laboratory supplies a fixed controller. For yes, give 10 all 39 additional units. For no, give one and admit 38 at the first service boundary after 10 issues once. No new payload travels. At 3 read just **posting 40** after the cut.

| Reading at 3 | What 10 reported | R per purchase | Inferred weight at 3 |
|---|---|---:|---:|
| Receipt | Above threshold | 150 | 517 |
| Issue | Below threshold | 144 | 2013/4 |

On this two-choice menu the single bit suffices. Both books contain 21 new receipts and 21 issues at 3. Even the numbers of uses of each door agree. Reversing the code reverses the inference. At every budget from 1 through 38 the two patterns give identical signed books at 3. At 40 the same test succeeds. Thus 39 is minimal **for these two admission patterns on these histories**. The [320 recorded continuations](paid_report.json.gz) include both patterns on each history, 40 budgets and both priorities, each repeated under reversed traversal. Holding the pattern fixed removes the distinction in the new signed book at 3.

The controller consulted only 10's earlier receipts and its own issue for the split. Its budget, choice rule and starting cut are supplied. The reply can help reconstruct an earlier interval. It arrives too late to set a clock during that interval. A [separate test](MARKED_TIME.md) shows how actual marks constrain earlier dates and why equal delays fail on two specified paths.

## Why all eight clocks are constrained

Let $W_i=(T_i/c_i)^2$ for durations T on a matched block and fixed gains c. Assume $W_i=N_i$ on the original 3 and 10 funding line. In a stationary spherical vacuum description at fixed radii and fixed $\lambda$,

$$
c_i^2 W_i = D^2(1-\lambda r_i^2)-2D^2 M/r_i.
$$

D is a normalization for comparing intervals. Only the observers keep clocks. Every row lies in the span of two rows, $D^2$ and $D^2M$. Balance, A and B already contradict any strictly increasing transformation of each local count alone. The 3 row is constant and positive, the 40 row changes once, and the 19 row changes again at fixed 3 and 40. These rows have rank three.

Keep the end readings $W_{19}=L$ and $W_{40}=R$. The two rows are independent on the original line. Solving there forces the following weights on **every** additional trial of the same band. Write $G_i$ for grants and $N_i$ for receipts over a full block. Neither end receives grants.

| Observer | Required W | $W-N$ |
|---|---:|---:|
| 8 | $3L$ | $G_8$ |
| 23 | $3R$ | $G_{23}$ |
| 21 | $(9L+3R)/8$ | $-(G_{21}+3G_{38})/8$ |
| 38 | $(3L+9R)/8$ | $-(3G_{21}+G_{38})/8$ |
| 3 | $(21L+55R)/24$ | $(G_{21}+3G_{38})/8+G_{23}$ |
| 10 | $(55L+21R)/24$ | $(3G_{21}+G_{38})/8+G_8$ |

The final column is an exact accounting identity. Substitute $G_i=I_i-N_i$ and count one incoming payment per turn of each neighbouring payer. The replay checks the linear identity on a basis of eight independent turn counts. At 8 and 23, W counts issues. Both pairs (21,38) and (3,10) can reconstruct the entire table by comparing how often they heard from 8 and 23 respectively. This comparison uses original receipts. Its physical transmission is a separate question.

At 3 in C versus D the required duration ratio is $\sqrt{188/183}\simeq1.01357$. Any deterministic local reading from just those histories gives one. Even the best common value has at least 0.67% relative error on one trial, since $(q-1)/(q+1)>0.0067$ for that ratio q. An unrecorded wait to a matched boundary, a changed end clock or different source support could change this test. On the [wide funding line](WIDE_PLAN.md), at least one of 3 and 10 would always require a correction. This conclusion does not assume which source gravitates.

## What to compare in free fall

At one unchanged station measure the [initial inward fractional areal acceleration](CYCLES.md#one-comparison-that-would-separate-them) $J=M/r^3-\lambda$ of a probe released from rest, on its own clock. Let $z=13(L-R)/(5(L+R))$. For balance, C and D it is $0,52/145,39/95$. Under the same band hypotheses a single ratio must satisfy

$$
\frac{J_C-J_{\rm bal}}{J_D-J_{\rm bal}}
=\frac{76}{87}\frac{1+B(39/95)}{1+B(52/145)} .
$$

Indeed after division by $L+R$ the two independent end rows are affine in z, with normalized slopes $\pm5/13$. Consequently $D^2/(L+R)$ is proportional to $1+Bz$ and M is a ratio of affine functions with this denominator. Positivity at $z=\pm1$ requires $|B|<1$. Every normalized row slope equals $B-2M'(0)/(r_i F_i(0)^2)$ with $F_i^2=1-2M/r_i-\lambda r_i^2$. Thus B is above both end slopes if M increases and below both if it decreases. A constant M cannot fit both endpoints. The predicted ratio increases strictly with B.

| Mass trend with z | Allowed ratio | If the original net fraction sets mass changes on the original line |
|---|---:|---:|
| Increasing | $(8/9,536/591)$ | $1162/1305$ |
| Decreasing | $(224/279,64/75)$ | $74/87$ |

The additional column uses $B=\pm145/338$ from [the two fraction proposals](CYCLES.md). Extrapolating mass from 3's fraction **alone** over all reallocations fails. The fraction is unchanged in balance, C and D. A direct [work comparison](WORK_TRANSFER.md) or [two pulse trains](TWIN_RATES.md) give further tests of the original line.

Both signs really can fit the corrected ratios. Take $\lambda=0$, $y=\pm z$, $b=145/338$, $c=6/13$, $M=(1+cy)/(1+by)$. For each row let s be its normalized slope in y after dividing by $L+R$. Set $r_i=2+2(c-b)/(b-s)$ and $c_i^2=(1-2/r_i)/W_i(156,156)$. Substitution gives $D^2=(L+R)(1+by)/312$. The replay checks both examples, including the [wide predictions](WIDE_PLAN.md). They are constructions in arbitrary units.

The released probe, independent source energy, physical timing, bearings and a derivation of G are still missing. A paid report establishes which comparison to make. It does not establish that the proposed weights are squared proper durations.

## Replay

Run `python3 -IBS modular_source.py` to check the forecasts, continued cuts, both priorities and the [entropy tests](RECEIPT_ENTROPY.md). In the project environment run `python -B acquire_modular.py` with no option, then separately with `--transfer`, `--report` and `--three`. Each checks both traversals against the preserved histories. See [the cheaper report](THREE_REPLIES.md) for the last option.
