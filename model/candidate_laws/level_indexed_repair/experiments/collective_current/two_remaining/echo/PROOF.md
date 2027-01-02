# Why two readers fit and three can disagree

**Level-indexed repair v0.1 · 1, 2a and 2b.** The final law remains open.
The dates below are variables in a test. Readers supply only their
ordered receipts and the credits they report. The last two arguments
use the [payment rule](../../../../SPEC.md) as well.

## A window for one receipt

Let $a_i$ be the latest B credit known at A receipt $i$, and $b_j$ the
latest A credit at B receipt $j$. Their lengths are $m,n$. Both lists
are nondecreasing. Zero means no news. For $p=b_j$ let $q$ be the first
$i$ with $a_i\ge j$, or $m+1$ if absent. Causality requires $p<q$.
Use $x_i,y_j$ for strictly increasing dates on the two books. Each
receipt immediately sends news with constant delays $d$ from A and $e$
from B. Each reader knows every delivery up to and including its date.

Set $r=d+e$ and $Y_j=y_j+e$. Both reports hold precisely when

$$x_{q-1}<Y_j\le x_q,\qquad x_p+r\le Y_j<x_{p+1}+r.$$

Omit endpoints outside the book. Intersecting the windows gives

$$x_{q-1}-x_{p+1}<r\le x_q-x_p.$$

For existence we can make both inequalities strict. Decrease each
positive $r$ a little, retaining all finitely many strict lower bounds.
The lower edges of the windows are nondecreasing. Replace missing lower
edges by a common number below all finite endpoints. Add a strictly
increasing positive perturbation smaller than every window width.
This inserts all B dates in order. Any positive split of $r$ works
after shifting the B origin. For integer inputs [dates.py](dates.py)
adds $j/(n+1)$ and clears denominators. For several partners, use the
same $x$ in every window. The final integer rescaling in each check is
a change of units for **both** books.

## One partner always fits

Let $f(i)$ be the first B receipt reporting at least $i$ and $g(j)$
the first A receipt reporting at least $j$. Send absent and past-end
indices to the other book's past-end index. Then $F=g\circ f$ is
nondecreasing and $F(i)>i$ for every real A index. We will make $F(i)$
the first date strictly beyond $x_i+1$, avoiding ties.

Insert $x_k$ in order. Let $t$ be the last index with $F(t)\le k$,
or zero. Place it above $x_{k-1}$ and $x_t+1$ where present, and
below $x_{t+1}+1$ if $t+1<k$. The earlier choices ensure
$x_{k-1}<x_{t+1}+1$ in this last case, since $F(t+1)>k$.
The other lower bound fits by monotonicity of the dates. When $t+1=k$
the upper constraint is automatic. This proves existence by induction.

For $p=b_j>0$, $f(p)\le j$ gives $F(p)\le q$, hence $x_q>x_p+1$
when the right endpoint exists. For $p<m$, $f(p+1)>j$ gives
$F(p+1)\ge q$, hence $x_{q-1}<x_{p+1}+1$ when present. The windows
therefore work with $r=1$, including missing returns and empty books.

To keep the numbers small choose the integer part of each date as
$h_k=\max(h_{k-1},1+h_t)$ with $h_0=-1$. This is the least possible
level above the finite lower bounds, starting at level zero. Within
that level the bounds leave an open interval of fractional parts by
the same induction. The code records only their strict ordering and
uses a topological sort to give distinct ranks divided by $m+1$.
It checks both the crossings and the original reports exactly.

## Two partners can force opposite orders

Suppose B gives $(p,q)$ and C gives $(u,v)$ with $p<u<v<q$.
The windows imply

$$r_B>x_{q-1}-x_{p+1}\ge x_v-x_u\ge r_C.$$

A second such comparison with B and C interchanged rules out **all**
increasing assignments at A. This is a sufficient test. Positive fits
in the [full comparison](README.md) have explicit certificates.

Even with varying delays, a missed outward credit $p+1$ and missed
return $j$ require their two delays to sum to more than
$x_{q-1}-x_{p+1}$. Credit $u$ and the successful return at $v$ give
the opposite weak bound for C. This uses delivery of the named
announcements even when their order can change. Add the reversed
comparison. The sum of the four directional ranges must exceed the
two excess lengths. In the example these are $x_3-x_1$ and
$(x_{57}-x_{55})+(x_{60}-x_{59})$, together at least five minimum gaps.
The bound uses the units of the proposed dates.

## A deadline in actual credits

Take an ordinary settling opening with A on the first sending lane,
four units at A, positive stock elsewhere and no further grants.
A and B are reciprocal working neighbours with one contact each way.
Each intake contains at most one payment per slot. Each working station
pays at least the size of its last intake at the next dispatch, since
it kept one unit and takes at most three. A pays three initially and
then exactly its intake. Its dispatch after credit $i$ ends at issue
$i+3$ whenever that intake ends at $i$.

Consider B receipt $j$ reporting $p$. Issues $p+4$ through $p+9$ from
A all carry at least $p+1$. Two are to B by the cyclic rule. Write
$k,k+3$ for their issue numbers. Both receipts must follow $j$, even
if the first belongs to the same intake. By the B dispatch after the
second, B has issued at least three payments carrying $j$, counting
the one due to $j$ itself. At least one pays A directly.

* If the second issue never occurs, $m+3<k+3\le p+9$, so $m\le p+5$.
* If A learns $j$ before the dispatch containing $k+3$, its previous
  dispatch ended by issue $p+8$, at credit at most $p+5$. Even a full
  subsequent intake gives $q\le p+8$.
* Otherwise, between the two issues to B, A has taken no payment from
  B. Every such payment would carry $j$. Thus the dispatch containing
  $k+3$ has size at most two and ends by issue $p+10$, at credit at
  most $p+7$. The direct reply must arrive in the next intake at the
  latest. At most $s$ slots precede it, so $q\le p+8+s$.

Causality gives $q>p$ for a completed return. The missing case is
possible only in the first branch. These arguments use service order
to prove implications for credits. No service duration enters.

## Two consequences

**Sampling at A.** Between $p$ and a completed $q$ there are at most
nine strictly intermediate receipts. At stride nine at most one is
retained. For a missing return even the remaining suffix has at most
five receipts. In either case the reduced indices satisfy
$1\le q'-p'\le2$. Thus unit gaps at A and $r=1/2$ satisfy the strict
windows for every partner, whatever the first retained receipt.
The [stride-eight example](README.md) rules out extending that guarantee
to eight. It makes no claim of uniqueness of the fit.

**A third reader.** Let C be a different working neighbour of A
reporting A credit $c$. If B receipt $j$ is in that past, it brings
$p$ with it. If $c\ge p+8+s$, a return exists and A has learned $j$
by $c$. News passes on through every subsequent payment in the path.

The mark at C increases by at most five in one receipt. A's first
dispatch reaches C and carries zero. After any direct payment to C,
at most three further issues reach the next direct payment, with at
most two more in its dispatch. The increase in A credit between
dispatch ends is the number of intervening issues including the later
dispatch. Before processing that next payment, C can already learn
the mark of that dispatch by another route at most. It cannot learn
a later A credit before a payment carrying it has left A. This also
covers a final partial cycle. Consequently the first C receipt reached
by $j$ has $p\le c\le p+12+s$, by adding at most five to the last
integer below $p+8+s$. Start from zero if it is C's first receipt.
