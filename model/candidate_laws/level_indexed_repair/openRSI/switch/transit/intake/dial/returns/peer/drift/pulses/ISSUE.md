# What must an outgoing message at 71 contribute?

**2b · bounded Level 202, q97, seed 1477.** On one purchase an issue from 71 to 100 must add more than **three sevenths** of a local pulse unit at 170 to the timing formula. Yet counting only receipts at 71 fits all 18 trials in the [later experiment](../../../../radar/WITHIN.md). A second issue on one of those 18 decides a flight comparison if its contribution is small enough.

[Original clock family](../../../../radar/DISPATCH.md) · [Replay](issue.py) · [Different test at 106](PRICE.md)

**Scope of the lower bound.** It assumes exactly the four outside readers below. Including [135 alone](PAYER.md) instead permits zero price at 71 and changes the flight prediction.

[A separate clock comparison](STOPS.md) tests how accurately prices from the signed books can reproduce these dates.

## The two purchases

Use the signed books after 18's receipt 57. With the usual priorities give each buyer seven extra units and add one more each to the indicated pair on the named opening. At 131 count receipts $A_i$ from 170. At 170 count receipts $B_j$ from 135. Write $D_i$ for the issue at 170 matched to $A_i$ and $F_i=t(A_i)-t(D_i)$ for its flight.

Observers compare the four signed prefix lengths $X$ from 77, 106, 50 and 71 reaching each pulse by local order and matched payments. These are reconstructions from the disclosed books. The timing hypothesis, in units of 170's positive local pulse contribution $Q$, is

$$
 t(A_i)=a+(i-1)p+f(X_{A_i}),\qquad t(B_j)=b+j+f(X_{B_j}).
$$

Here $p=P/Q>0$. Allow fresh origins and a fresh common function on each purchase. Require strict causal order. Let $c\ge0$ bound the increase of $f$ for one more issue from 71 to 100 when the other three lengths stay fixed. This comparison places no condition on untracked journals.

| Opening and extra buyers | Pair | First three lengths on both sides | Length at 71, A to B | Receipts in both prefixes at 71 |
|---|---|---|---|---:|
| A, 44 and 71 | $A_{20}, B_{24}$ | 204, 136, 260 | 268 to 269 | 127 |
| B, 0 and 46 | $A_{28}, B_{33}$ | 270, 190, 334 | 335 to 336 | 161 |

Both additional entries are issues to 100. The two increases in $f$ may differ.

## The lower bound needs only opening A

On the first purchase $B_{21}\prec A_{17}$ and $B_{29}\prec A_{24}$, with equal $X$ within each pair. Also $A_{20}\prec B_{24}$. Write $u$ for the first increase in the table. The origin difference $a-b$ exceeds both $21-16p$ and $29-23p$ and lies below $24-19p+u$. Consequently

$$
 u>\max(3p-3,5-4p)\ge 3/7.
$$

Even a new rate ratio for every purchase cannot save a reader that forgets only the issues from 71 to 100. Counting only 71's receipts also fails here. On the 18 later trials that last reader passes every order check with $P=23,Q=20$, a weight of 10,000 on each of the four counts and a free origin difference. It ties the last pair on 13 trials, including 0 and 46.

## Exact limits across 3,275 settings

Require the same $p$ across the [earlier 3,257 settings](../../../../radar/DISPATCH.md) and the 18 later ones. The dates exist exactly when

$$
 \frac87<p<\frac76,\qquad c>3p-3.
$$

The three tied comparisons on opening B with seven extra units each give the two limits on $p$. The first purchase above gives the remaining inequality.

For sufficiency the replay uses integer units and the contribution
$10000(X_{77}+X_{106}+X_{50})+C X_{71}$. On each book pair it computes the offset interval from the last B preceding each A and the first B following it. The two pulse trains are increasing internally. For $(P,Q,C)=(8,7,3),(7,6,3)$ the least interval width is zero. For $(23,20,10)$ and $(46,40,19)$ it is one. Use the midpoint.

Divide all dates by their respective $Q$. For any interior $p$, mix a sufficiently small positive fraction of a strict example with a combination of the two endpoints chosen to keep that $p$. This gives strict dates at a price arbitrarily close to $3p-3$ from above. Raise the price to $c$. Signed prefixes are nested on every ordered pair, so no gap shrinks. The remaining entries can be inserted in a topological order between their dated ancestors and descendants. This construction even uses a common linear function across purchases.

For example at $P=46,Q=40$, allowing new origins and prices on the other three readers gives $C>18$. The [earlier limit of 21](../../../../radar/WITHIN.md#a-control-with-one-different-issue) holds with those other choices fixed.

## When must payment 28 take longer?

On opening B with 0 and 46, $A_{17}$ and $B_{21}$ have equal $X$. The issues obey $B_{21}\prec D_{17}\prec D_{28}\prec B_{33}$. Write $v$ for the second increase in the table. Then

$$
 F_{28}-F_{17}>11p-12-v\ge11p-12-c.
$$

For each feasible $p,c$, **the sign is forced exactly when $c\le11p-12$**. Thus at $P=46,Q=40$ the range that both fits all settings and forces the sign is $18<C\le26$ with $C=cQ$. If $p$ is unknown but common, the corresponding range is $3/7<c\le4/7$. Above it choose $p$ sufficiently close to $8/7$.

The sign threshold at fixed $p$ also works on 0 and 46 **alone**. Its tied comparisons $B_3\prec A_2$, $A_{10}\prec B_{13}$ and $B_{21}\prec A_{17}$ give exactly $8/7<p<5/4$. Here any $c\ge0$ is feasible. Keep every entry at 71 except issues to 100, weight the four counts by 10,000 and check weak order at $(8,7),(5,4)$ and strict order at $(23,20)$. Interpolate as above, then add $c$ per omitted issue in normalized units. On this purchase the number omitted is a function of the signed length at 71.

### Controls at fixed pulse dates

Use the appropriate construction with $v=c$. Suppress $t$ on the pulses. The ties at 10 and 17 give $0<d=A_{17}-B_{21}<7p-8<1$. The replay checks the full payment graph. At the two issues, the nearest earlier and later pulses in each train give the open windows

$$
 \max(A_{16},B_{21})<D_{17}<\min(A_{17},B_{22}),\qquad
 \max(A_{27},B_{32})<D_{28}<\min(A_{28},B_{33}).
$$

Since $A_{16}\prec B_{20}$ and the B gaps are at least one, $F_{17}$ may take any value in $(0,d)$. The lower limit for $F_{28}$ is $\max(0,d+11p-12-c)$. Its upper limit exceeds that lower limit because both earlier pulses precede both later pulses in its window. Above the price threshold the lower limit is below $d$. Choose both flights equal strictly inside the overlap, then move one issue a little either way. The issue windows are disjoint and ordered. All other pulse dates stay fixed.

On the five other trials with 46, the first three lengths sum to at least 17 more at $B_{33}$ than at $A_{28}$ and the fourth increases too. The common linear construction places $A_{28}$ before $B_{33}$ for **every feasible common rate and cap**. The same windows then admit all three flight comparisons on each trial. On the twelve trials without 46 the matched lengths already [force the positive sign](../../../../radar/WITHIN.md#one-assumption-removed).

Run `python3 -IBS issue.py` here. The replay uses the pinned projections for the earlier settings and reconstructs the A witness and all 18 later trials from signed books. These are conditional bounds on dates. No upper price or independent elapsed time is measured by fitting order. A gravitational inference still needs clocks and a source measurement on the same history.
