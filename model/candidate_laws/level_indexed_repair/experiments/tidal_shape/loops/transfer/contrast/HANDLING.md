# Can a busy reader change the clock result?

**2b · Level-indexed repair v0.1.** On the [two redesigned purchases](README.md), **all 205 gaps at 0 and 5 still follow if handling extra receipts can only add time** in the model below. On B even the round through 83 at 110 stays fixed. On A it can equal or exceed the reference round. If a reader can also handle a larger intake faster, exactly 127 of the 205 consecutive gaps remain fixed. The rest can move while every book stays unchanged. No physical time unit or final law follows.

## Allow different delays at different readers

Take one purchase and one priority at a time. At each intake close $x$ let $w_x$ be the number of receipts in that intake. The book gives this number, from one to three. Allow each station $u$ a separate sending adjustment $a_u(w)$ and receiving adjustment $b_u(w)$ for each width. Take both to be zero at width one, absorbing that case in the base contact price $p_{uv}$. For a retained arrow from $x$ at $u$ to $y$ at $v$ suppose

$$
t_y-t_x=p_{uv}+a_u(w_x)+b_v(w_y)>0.
$$

This model allows a delay at either end. It keeps the width adjustment at a station independent of the other endpoint. Delays depending on a particular payer, earlier traffic or the detailed order within a group need a further test.

Set $s_x=t_x-b_u(w_x)$ and $h_u=a_u+b_u$. Then

$$
s_y-s_x=p_{uv}+h_u(w_x).
$$

Sum along signed paths and eliminate the differences between routes, as in the [fixed-price comparison](README.md). Write $R=p_{0,5}+p_{5,0}$ and $T=p_{110,83}+p_{83,110}$. The [integer check](handling.py) gives three identities on the same recorded transfers at each priority.

* At 0 and 5 both $h_u(2)$ and $h_u(3)$ vanish.
* Every successive difference of $s$ at 0 or 5 still equals its previous integer multiple of $R$.
* On A and B, $T-R=h_{112}(2)=h_{180}(2)$. On B alone this also equals $-h_{223}(2)$.

These calculations use local widths and matched payments throughout. The uniform-price solution of the original problem supplies strict dates here too.

## What survives without knowing the handling prices?

If $a,b$ are individually nonnegative, their zero sums at 0 and 5 make both adjustments vanish there. So the differences of $s$ are the differences of $t$. All 103 gaps on A and 102 on B are fixed. On A the identity at 112 gives $T\ge R$. On B the opposing signs at 112 and 223 force $T=R$. Thus the [two-unit lower bound](README.md) for B stays sharp in this larger class. Every cheaper alternative already failed with zero adjustments.

If signed adjustments are allowed, two closes of the same width at one station still cancel the receiving term. This covers 65 consecutive gaps on A and 62 on B. To change every other gap, begin at a strict uniform solution. At 0 and 5 set $b_u(w)=\delta(w-1)$ and $a_u(w)=-b_u(w)$. Shift each close there by $b_u(w)$ and keep the other dates. Each edge equation still holds and $R$ stays fixed. A sufficiently small positive $\delta$ preserves every strict comparison on these finite books. The 38 remaining A gaps and 40 remaining B gaps all change. The same test applies to a longer interval whenever its two closes have equal width.

## A reader that dates the last payer

Now allow a stable shift $\ell_v(j)$ of the reported date at $v$ when its intake ends with payer $j$. Add the shift at the receiving close and subtract the one at the sending close in the equation for the reported difference. In a finite strict solution small shifts preserve every recorded order. In particular a difference at one reader changes if its endpoint payers differ. There is no need to change the underlying contact prices.

On A only 30 gaps have the same final payer and 15 of those also have the same width. The counts on B are 36 and 16. Thus **66** survive a free payer offset with nonnegative handling, and **31** survive it with signed handling. To see exactness, choose distinct small shifts for the three payers, then choose the width shift above still smaller. No previously changed gap returns to its former duration. Equality of both labels cancels both shifts.

The [same-payer test](OFFSETS.md) selects longer intervals to avoid this ambiguity. A delay depending separately on each visit would require a further comparison.

## A control for the contrast at 110

To see that the qualification on A matters, start with constant directed prices. Change the following terms by the indicated multiples of a small positive amount, leaving the rest fixed. Put all handling changes on the sending side.

| Terms on A | Change |
|---|---:|
| $h_{112}(2), h_{180}(2)$ | +1 |
| $p_{110,83}, p_{272,223}$ | +1 |
| $p_{190,227}$ | +2 |
| $p_{83,114},p_{180,141},p_{184,147},p_{227,180}$ | −1 |

On B additionally change $p_{180,223}$ by $-1$, $p_{223,176}$ by $+1$ and $h_{223}(2)$ by $-1$. That last change requires the signed model. In each case $T-R$ changes by one increment. The checker propagates the proposed increments from an arbitrary origin per component and verifies every edge. As before, finiteness allows the change to be small enough to preserve positive delays and strict order.

Run **python -IBS handling.py** here after the [archive checks](README.md#verification). The two priority orders repeat the same counts. These are exact alternatives on those records. To distinguish them, an independent instrument could compare equal and unequal intake widths at 0 or 5, or bound any speedup at 112 and 223. The records alone cannot certify the handling assumption.
