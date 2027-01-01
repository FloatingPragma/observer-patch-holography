# Why passing every pair can miss a variable clock

**2b · level-indexed repair v0.1 · bounded Level 202.** Compare [three local books](README.md) during a single uninterrupted release. A tick here runs from one receipt to the next at the same home. Ask whether labels in one ordered time coordinate can respect all the observed precedences with constant tick lengths at each home. This is a necessary consistency test for that choice of clocks. It imposes no propagation speed, synchronization convention or known ratio of rates. A successful fit does not calibrate proper time. The final law remains open.

## Which inequalities enter?

Keep each signed book in order and match successive issues along each door to the successive receipts at its other end. Propagate the latest known receipt number of one observer through the [matched tickets](../books.py), taking the maximum on receipt. This recovers exactly the earlier receipts that have a directed path to a given receipt. Within an observer's book it suffices to keep the latest one. Earlier credits can be dropped when restricting both ends to this batch. The calculation uses every intermediate home, including those outside the triple. It supplies no order between unrelated events.

Write $X_i<Y_j$ when receipt $i$ at X has a path to receipt $j$ at Y. Require a strict inequality of their labels too. Constant ticks give labels $s_X+i r_X$ with $r_X>0$ and arbitrary origin $s_X$. For fixed integer tick lengths the origin constraints have the form

$$
s_Y-s_X > i r_X-j r_Y .
$$

The [exact check](clocks.py) adds $1/3$ to each right side and uses weak inequalities. This loses no strict fit here. Every simple cycle has at most three edges and must have strictly negative integer sum before the addition. After it, no cycle has positive sum. Taking the largest path weight into each home from arbitrary zero starts therefore supplies origins. Two edges suffice for three homes after removing cycles. The check tests every inequality on the resulting origins. The exclusions below also cover arbitrary positive real tick lengths.

## Same three books, different joint answer

Let $X,Y,C$ be 97, 101 and C. Number their last 9, 4 and 5 receipts from one. For direct A and donor B each pair admits tick lengths taken from $(7,4,6)$, choosing the origins afresh per pair. For donor B one set of origins works across the three. Direct B also admits a joint fit at these lengths.

Direct A and donor B differ in only one comparison of latest receipts. At $X_9$ the latest credit from C is 5 on direct A and 2 on donor B, counting within these five. For example, on direct A the fifth reaches 97 through homes 2, 25, 12, 15 and 8. The following five paths on direct A suffice.

$$
Y_1<X_6,\quad X_7<Y_3,\quad Y_4<C_3,\quad C_1<X_6,\quad C_5<X_9 .
$$

Use the same symbols for the labels. Put

$$
a=X_7-X_6,\quad b=Y_3-Y_1,\quad c=Y_4-Y_3,
\qquad d=C_3-C_1,\quad e=C_5-C_3,\quad f=X_9-X_7 .
$$

Then $b>a$, $d>a+c$ and $f>c+e$. Adding the three positive differences gives

$$
(f-2a)+(b-2c)+(d-e)>0 .
$$

All three terms would vanish for constant ticks, even at unrelated rates. **At least one mean tick changes.** Either the last two ticks at X average longer than the preceding tick, the first two at Y average longer than the last, or the first two at C average longer than the last two. If every one of the five paths takes at least $\delta$ in a chosen unit, the sum is at least $8\delta$ by counting two, three and three path gaps in the three differences.

There is no measured positive $\delta$ here. In fact $X_i=i-6$, $Y_i=(i-1)/2$ and $C_i=3(i-1)/4$ satisfy every weak comparison. Mix these labels with an arbitrarily small positive fraction of any strict ordering of the finite events. This gives strict fits as close to constant ticks as desired. Each home alone can also account for the entire failure. The check gives three examples, allowing new origins in each.

| Tick lengths at X, Y, C | Single change |
|---|---|
| 7, 4, 6 | Lengthen the tick ending at $X_8$ by 3 |
| 5, 3, 4 | Shorten the tick ending at $Y_4$ by 2 |
| 7, 4, 6 | Shorten the tick ending at $C_4$ by 3 |

## A second triple forces a finite spread

Take **all** batch receipts at $U=27$, $V=101$ and W. In each of the 15 openings every pair admits a fit, even with one vector of tick lengths per opening. Seven openings admit joint constant lengths. For the other eight the table gives the sharp lower limit on $r$, the largest of the three within-home ratios of longest to shortest tick. The [case list](clocks.py) specifies the openings and the positive certificates. The triples and bounds were found on the existing records.

| $a$ | $d$ | Openings | Infimum of $r$ rounded to six places |
|---:|---:|---:|---:|
| 1 | 15 | 5 | 1.195823 |
| 1 | 14 | 1 | 1.279019 |
| 2 | 13 | 2 | 1.678574 |

In each case the records give

$$
U_a<W_d,\quad V_1<U_3,\quad V_4<U_5<W_{23},\quad W_{21}<V_2 .
$$

Set $h=3-a$, $N=21-d$, $S=W_{21}-W_d$ and $T=W_{23}-W_{21}$. The $N$ ticks of W compared with its next two give $S/T\ge N/(2r)$. At U the $h$ ticks up to receipt 3 take at most $hr/2$ times the next two. At V the first tick takes at most $r/2$ times the next two. Hence

$$
W_{21}-rT/2<V_1<U_3<W_d+\frac{hr}{2+hr}(S+T).
$$

It follows that

$$
\frac{N}{2r}\le\frac ST < \frac{(h+1)r}{2}+\frac{hr^2}{4},
\qquad hr^3+(2h+2)r^2>2N .
$$

The positive root of the equality is a strict lower bound. To see it is sharp, temporarily let $r$ equal that root and allow ties between homes.

* Set $W_i=i-d$ through 21 and $W_i=N+(i-21)r$ thereafter.
* Set $V_1=N-r^2$ and $V_i=N+(i-2)r$ thereafter.
* For U use straight lines through $(a,0)$, $(3,N-r^2)$ and $(5,N+2r)$, continuing the nearest slope beyond the endpoints.

Both slopes are positive. Their ratio is $r$ since $2(N-r^2)=hr(2r+r^2)$. The W and V ticks also have ratio $r$. To verify every other path, bracket the root between successive thousandths by exact substitution. Each later label minus earlier label is a polynomial $p$ of degree at most two in $r$. At the ends $l,u$ and midpoint $m$, the check verifies $p(l),p(u),4p(m)-p(l)-p(u)\ge0$. These are the coefficients in the nonnegative basis $(1-t)^2,t^2,t(1-t)$ with $r=l+t(u-l)$. So every weak comparison holds at the root.

As before, mix in a vanishing fraction of any strict ordering. All within-home tick lengths remain positive and their ratios approach the table limits. No strict fit attains the limit. The spread applies to these receipt labels in a common coordinate. It cannot say which observer's physical clock runs differently or what caused the differences.

## One clock rule across all 15 preparations

A different question gives a stronger bound. Can each home use **one list of positive tick lengths indexed by its own receipt number since formation**, whatever the preparation? Let the three origins change independently on every copy. Test only paths within the uninterrupted batch as before. An observer may use a different list from its neighbours. A list cannot depend on the preparation, payer, prior issue record or a laboratory mark. This tests a particular class of clocks.

Let $r$ be the largest within-home ratio of longest to shortest tick. Then

$$
r>1+\sqrt{7}\simeq 3.646 .
$$

This limit is sharp for the entire menu. It already follows from **two** openings. The index convention matters. On direct ABC, U has one receipt before the batch. On blank it has none. V and W start the batch with no receipts on either. All indices below count from formation.

| Opening | Paths inside the batch |
|---|---|
| Direct ABC | $U_3<W_{13},\quad W_{21}<V_2,\quad V_4<U_6$ |
| Blank | $W_{17}<V_1<U_3,\quad W_{22}<V_3,\quad U_6<W_{23}$ |

Translate the origins however needed on each copy. The span $X=U_6-U_3$ stays the same, as do the three successive V ticks $a,b,c$. Write $P,Q,R,S$ for the W gaps between successive members of the list $13,17,21,22,23$. Use the shortest W tick as unit. Write $r_V,r_W$ for the two individual ratios. Then $P,Q\ge4$ and $R,S\le r_W$.

Direct ABC gives $X>P+Q+b+c$. On blank, $X<Q+R+S$ and $X<a+b+S$. Comparing the first bound with each of the other two gives

$$
4+2a/r_V\le P+b+c<R+S\le 2r_W,\qquad
8\le P+Q<a-c+S\le (1-1/r_V)a+r_W .
$$

Thus $a<r_V(r_W-2)$ and $8<r_V(r_W-2)+2$. In particular

$$
r_V(r_W-2)>6 .
$$

No bound on U's tick ratio enters. W's longest tick exceeds twice its shortest however V varies. If V is regular the factor must exceed eight. Taking $r$ at least both ratios gives $r^2-2r-6>0$, as claimed. This argument needs the same U span on the two copies. Counting from the grant instead of from formation changes that assumption. It never compares an absolute date on one copy with a date on the other.

### Attaining the limit with weak comparisons

Put $q=1+\sqrt7$. Before choosing origins, give the three observers these labels in receipt order.

| Home | Labels |
|---|---|
| U | $1,\ 14-2q,\ 14,\ 16,\ 18,\ 18+2q,\ 20+2q$ |
| V | $16,\ 22,\ 20+q,\ 18+2q$ |
| W | $0,1,\ldots,20,\ 20+q,\ 20+2q,\ 21+2q$ |

The ratio at U is $2q/2$, at V it is $6/(q-2)=q$ and at W it is $q$. The [check](clocks.py) verifies the existence of origins independently for each opening at both $q=7/2$ and $q=4$. For each ordered pair take the largest required origin shift. No two- or three-home cycle has positive total. The labels are affine in $q$, so interpolating the origins gives a weak fit at the desired root.

A **single** strict fit across all openings is needed for sharpness. Use the same three lists on every copy, again allowing separate translations.

| Home | Strict example |
|---|---|
| U | $17,94,214,244,274,388,418$ |
| V | $242,338,362,386$ |
| W | $0,15,30,\ldots,300,360,420,435$ |

Now every cycle present on each copy has negative total. Mix any small positive fraction of this example into the weak fit, including the corresponding translations. Strict comparisons hold on all openings and the largest ratio tends to $q$. The example is a control. A clock rule independent of the source can explain all the tested orders **among U, V and W**. Different lower bounds on different preparations alone therefore do not establish that the source changed the rate of a physical clock.

Adding a fourth home can overturn that conclusion. Let H be W's neighbour ending 788049. Direct ABC gives $H_6<W_3<W_7<H_{10}$. Blank gives $W_3<H_6<H_{10}<W_7$. No preparation-independent lists at W and H with free translations admit both. The [check](clocks.py) uses the matched books. The [two registered readers](../reversal/README.md) test a larger class that allows a new rate as well as a new origin for each reader on every copy.
