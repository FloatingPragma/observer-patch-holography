# How many readings rule out the proposed clocks?

**2b · bounded Level 202, seed 1477, q97.** On 14 of the [18 opening B purchases](../../../../radar/WITHIN.md), just three paired stops exclude every nonnegative mixture of receipts, issues and longest payment paths as a way to realize the proposed pulse dates. With buyers 27 and 46, **four are necessary** for this test. A fifth stop tests clocks that price each partner separately.

[Signed books](../../../../radar/within.json.gz) · [Replay](stops.py) · [Earlier four stops](../../../../radar/WITHIN.md#four-stops-rule-out-mixed-counters) · [Flight comparison](ISSUE.md)

## Which clocks are being compared?

Use the usual purchase with one unit moved from 46 to 14, seven extra per buyer and one extra each at the indicated pair. After 18's receipt 57, $A_i$ is 131's $i$th receipt from 170 and $B_j$ is 170's $j$th from 135. Within each paired stop below the same signed prefix of **every one of the other 317 books** has reached both receipts through the payment history. This is checked after disclosure. The two receipts can occur at different times.

The proposed dates advance by $P>0$ per A pulse and $Q>0$ per B pulse, with arbitrary origins and a common function of all the outside prefixes added to each date. At each paired stop that function cancels in the date difference. So over an interval from $(A_i,B_j)$ to $(A_{i'},B_{j'})$, the duration at 131 minus the duration at 170 must be

$$
 \Delta=(i'-i)P-(j'-j)Q.
$$

Test this against a second prescription for those same durations. Weight the interval counts of receipts, issues and [longest payment path](../../relay/contact/README.md#what-the-path-length-measures) by $(r,i_A,x)$ at 131 and $(s,i_B,y)$ at 170. The two triples may be chosen independently on every purchase. All weights are nonnegative. Count local entries after the first receipt through the last, and restart the path at the first receipt of each interval. All tests were selected on the records.

## Three pairs on fourteen purchases

Use $(17,21),(25,30),(26,31)$, listing A and B indices. The replay finds all three full prefix matches except on 5 and 12, 5 and 27, 12 and 25, and 27 and 46.

| Interval | Pulse counts at 131 and 170 | Counts at 131 | Counts at 170 |
|---|---|---|---|
| First | 8 and 9 | 27, 27, 48 | 24, 24, 48 |
| Second | 1 and 1 | 3, 3, 6 | 3, 3, 6 |

Subtract eight times the second difference from the first. The path contributions vanish separately. The two prescriptions would require

$$
 -Q=3(r+i_A).
$$

This is impossible. Even allowing an error of $\epsilon Q$ on each of the six dates requires $36\epsilon Q\ge Q+3(r+i_A)$, since the coefficients on the three date differences are $-1,9,-8$.

## Four pairs on all eighteen

Use $(19,23),(29,34),(31,36),(32,37)$. These are also identifiable on the completed books. Count backwards 13, 3, 1 and 0 payments from the last of the 32 at 131, and 14, 3, 1 and 0 from the last of the 37 at 170.

| Interval | Pulse counts at 131 and 170 | Counts at 131 | Counts at 170 |
|---|---|---|---|
| First | 10 and 11 | $32,32,h$ | $29,30,h$ |
| Second | 2 and 2 | $6,6,k$ | $6,6,k$ |
| Third | 1 and 1 | $3,3,l$ | $3,3,l$ |

The three path counts depend on the purchase and $k<2l$ on every one. From $\Delta_2-2\Delta_3=0$ we obtain $(k-2l)(x-y)=0$, hence $x=y$. The first difference less ten times the third now gives

$$
 -Q=2(r+i_A)+s.
$$

**Allowing for error.** Write $t=(10l-h)/(2l-k)$. Apply the coefficients $(1,-t,2t-10)$ to the three interval differences. This cancels both path contributions even with unequal weights and gives the same contradiction. On the four date differences the coefficients are $(-1,1+t,10-3t,2t-10)$. Since $5<t\le11$, the sum of absolute coefficients across the eight individual dates is $12t-36\le96$. An error below $Q/96$ per date cannot reconcile the two prescriptions on any of these purchases. These are sufficient margins, with $Q$ the local pulse term rather than a whole payment interval.

## Why three pairs can fail

On 27 and 46 the only full matches are $(17,21)$ and the four above. Check every A and B pair for equality on four outside books first. Among the survivors follow all predecessors to test full equality. There are ten ways to choose three matched pairs in order.

For each choice let $I_A,I_B$ be the two-component vectors of issue counts, and $H$ the common vector of path lengths. The replay finds $\det(I_A,H)>0$ and $\det(I_B,H)>0$ on all ten. Thus $i_A I_A-i_B I_B+(x-y)H$ can equal **any** target vector. Taking its determinant with $H$ fixes one scalar, attainable with nonnegative issue weights of opposite contributions. The remainder is parallel to $H$, with either sign available through $x-y$. One can add the same positive path weight at both readers. Restarting the path matters. The last two lengths are 36 and 30, but a single path across both has length 68.

This minimality concerns the two interval equations with independent weights and full outside matches. Additional timing data, a restriction on prices, or comparison with the rest of the dated order can impose further conditions.

## Prices depending on the partner

Allow a separate nonnegative price for every direction and partner at each observer. Retain one path coefficient per observer. In the second interval **each** signed count is exactly twice its count in the third. Thus $x=y$ still follows.

Add the matched stop $(17,21)$ and compare the interval from there to $(19,23)$ with the second interval in the table. Both pulse increments are two at each reader. Both new path counts are ten. At 170 the new interval has precisely the same signed counts by partner as the second. At 131 it contains one additional receipt from 96 and one additional issue to 96. Subtraction forces

$$
 r_{96}+i_{96}=0.
$$

Both prices must vanish. A partner-specific clock that advances on either contact therefore fails. With zero prices allowed, counting only the selected pulses at prices $P,Q$ satisfies the difference equations by construction. This does not establish a compatible dating of every signed event.

Run `python3 -IBS stops.py` here. The replay uses the supplied books and no scheduler times. The result excludes a joint description by the two proposed timing prescriptions. It leaves open a different clock, varying local pulse rates and a contribution that distinguishes the two observers at matched prefixes.
