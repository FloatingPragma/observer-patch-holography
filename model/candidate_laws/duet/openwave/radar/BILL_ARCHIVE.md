# Can these samples identify the bill?

**No individual bill is pinned down by the sampled readiness
ratios.** Two of three flight estimates round to the wrong odd
integer. In another archive both estimates round correctly, with
room for other integers once uncertainty and turns are included.

[Reader](bill_archive.py) · [Bill inequality](Bill.lean) · Duet L0 · 2a

Use an approved odd contact between a sign and a single. The
setting is fair after requiring both approvals and common funding.
Take the sign holder's answer $Y$ on its very next question, at the
destination for a move and at the same home for a hold. Include
waits, other kinds of question and ready answers when a peer waits.
Let $R$ be the move ready rate divided by the hold ready rate.
For a common possible bill $C$ the upper sector gives $32\log R=C$.
Other hands allow a turn contribution of magnitude at most
$64\,\operatorname{asinh}(\sqrt{6/25}\sinh(1/32))<0.980$.
These bounds apply to probabilities. The tables use sample fractions.

## One comparison per qualifying flight

Use the [unsteered flights](../impulse/README.md) with opening
price 9. In each release use the first 0–1 load offer with both
ready and at least nine halves at each home, enough for all three
bills. Reconstruct that threshold from prior payments before
reading the setting. The product $st$ labels the two signs, with
zero for an unwritten edge. Of 6,144, 6,144 and 2,048 starts,
respectively 3,092, 3,055 and 1,016 have no qualifying comparison
before or at departure. These contribute to neither rate.

| $st$ | Bill | Hold ready | Move ready | $32\log\widehat R$ | Joint 99% intervals | Equal-rate test |
|---|---:|---:|---:|---:|---:|---:|
| +1 | 3 | 1027/1550 | 1126/1502 | 3.952 | [0.599, 7.310] | $1.53\,10^{-7}$ |
| −1 | −1 | 1072/1544 | 989/1545 | −2.600 | [−6.254, 1.048] | 0.00152 |
| 0 | 1 | 341/518 | 362/514 | 2.160 | [−3.994, 8.330] | 0.124 |

The [flight generator](../impulse/flights.py) retained the next
question's mask at 0 after a hold. After a move it drew the answer
directly from the exact upper-sector price formula. This last
comparison therefore checks a projection using that formula.

Assume independent releases. At fixed $st$ reversing both signs
just exchanges the fair settings in the upper-sector projection.
The two signs therefore have identical sampling laws. Conditional
on the group sizes, each ready count is binomial. For simultaneous
coverage across all six rates use Clopper–Pearson bounds with
tail probability $.01/12$ and divide opposite endpoints. The last
column gives separate two-sided Fisher exact p-values for equal
rates. Both written panels reject equality at $.01/3$ each.
That test conditions on the combined ready total. The conservative
intervals use a different construction and admit multiple odd bills
in every panel. These are fixed-comparison calculations on previously
examined data.

## Repeated contacts of the sign from 0

The [ground launch archive](../free_age/README.md) contains full
native response masks. Follow only the sign starting at 0 across
all 806,997 questions in 6,144 releases through cancellation. Count
every accepted odd comparison of that sign. With three spare halves
at most one unit seam can be open. At 0 the available step opens
a seam. Away from 0 it reverses that seam. Those two pools are
known before the setting. The reader uses the address, acceptance
and answer masks without reading the debit or edge value.

| Holder before contact | Bill | Hold ready | Move ready | $32\log\widehat R$ | Score window | Odd bills after turn allowance |
|---|---:|---:|---:|---:|---:|---|
| At 0 | 1 | 3103/3840 | 3229/3893 | 0.835 | [−0.388, 2.087] | −1, 1, 3 |
| Away | −1 | 3367/4000 | 3185/3893 | −0.911 | [−2.103, 0.231] | −3, −1, 1 |

**Exploratory check.** The number of contacts depends on previous
answers. To test a uniform upper bound $p_m\le k p_h$ on the two
conditional probabilities, multiply one factor per comparison,
using $a=0.8$ and $t=5/64$.

$$
1+t\,[1_{\rm move}(Y-a)+1_{\rm hold}(a-kY)].
$$

For $1/2\le k\le2$ each factor is positive. Given the past through
approval but before the fair setting, its mean is
$1+t(p_m-kp_h)/2\le1$. A negative stake tests the reverse inequality.
If the next answer starts a new comparison, process the old answer
before revealing the new independent setting. This gives a
nonnegative supermartingale for each fixed bound through the
random stopping rule.

The windows are $32\log k$ between the two roots at product 400.
For a proposed constant bill check whether its allowed range
intersects this window. A true bill would have to violate one of
its two valid one-sided tests to be excluded. A bound outside
the tested ratio domain on the rejecting side can be weakened to
the nearest endpoint. For a fixed protocol the two directions
in two pools give a false exclusion bound of $4/400$ by a union
bound. The common bill can be fixed even when individual ratios
vary. The window is a test of bounds on those ratios.

The stake and centre were explored on this archive. The last table
therefore serves as a resolution check, without a fresh confidence
claim. With $k=1$ the largest log products in the two pools are
3.02 and 4.11, both below $\log 400$. Candidate lists use just the
clock comparison. The ledger supplies the reference bill.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.bill_archive
~~~
