# Can a third observer count the stored jobs?

**2a and 2b · OW-26 and OW-27.** Yes. After ten new units at 1475, observer 1993 received **one payment for each extra job** found earlier by two separate local tests. This held in all 32 comparisons. A different forecast failed. Two distant listeners lost both distinctions on the detour. The same records give a test of which entropy can balance an area at fixed volume.

[Forecast](JOB_COUNT_PLAN.md) · [Native acquisition](acquire_job_count.py) · [Signed records](job_count.json.gz) · [Replay](job_count.py) · [Earlier survey and notation](WORK_FACES.md)

## What reached the observers

Use the four preparations of [1477 low](THIRD_GRANT.md) on the bounded Level 202 patch. Keep the private additions hidden from the detectors. On separate copies measure the jobs at 1350 and 1852 by whether the next grant pays 1471 or 1719 before another receipt. Call the answers $Y,Z$. On a fresh copy make the [five survey grants](WORK_FACES.md). Match the original books through clearance. Then give 1475 ten units. Count new receipts on each observer's own book until clearance. Copies, grants and endpoints are laboratory inputs.

| Earlier jobs $YZ$ | New payers at 1993 in order | Receipts at 2281 and 2138 with launch from 2136 | Same listeners with launch from 1854 |
|---|---|---|---|
| 00 | none | 0, 0 | 0, 1 |
| 10 | 1854 | 1, 0 | 0, 1 |
| 01 | 1852 | 1, 0 | 0, 1 |
| 11 | 1852 then 1854 | 1, 1 | 0, 1 |

The three 2136 schedules informed detector selection by serial routing on previous books. The detour was withheld. All four schedules ran at both intake priorities. Clearing three units then seven gave the same table. Eleven preserved the counts. With nine, 1993 heard only on 11 for the three original schedules. On the detour it heard on 01 and 11. A count on 1993 alone cannot tell the two single jobs apart. The payer can.

**Follow-up found in the new records.** Ask 2136 and 1854 specifically whether **1993 paid them**. Their two answers are $[Y+Z\ge1]$ and $[Y+Z=2]$ on every ten-unit branch, including the detour. The next two outgoing doors of 1993 lead to these listeners in order. At the start 1993 retains one unit. It gets no grant in this block, so its issues at clearance equal its receipts. The answers follow from the count and the two doors. They give an independent check at the receiving ends of these same payments.

For any partition of those ten units into fixed batches the directed totals persist. To see this, compare the legal issues with any clearing sequence using all ten. Before a first excess issue the payer has received at most the comparison total from each predecessor, since each predecessor uses a fixed sequence of doors. It has received at most its full grant. Having already made all its comparison issues, it can hold at most the final retained balance, so it cannot pay. Reverse the comparison for equality. This argument concerns totals, and gives no duration for a payment.

## How much information is shared?

Give 00, 10, 01, 11 probabilities $a,b,c,d$. Set $r=b+c$, $u=r-1/2$, $x=d-a$ and $y=b-c$. The mean extra work is $W=1+x$. At a fixed priority the final segment of 1993's book distinguishes all four cases. The two direct reports together distinguish exactly three. Every function recoverable both from that book and from the pair of reports on the same trial factors through the count. This follows because both single jobs give the same pair. The pair recovers the count by addition.

Write $h$ for binary entropy in nats. There are three different questions.

| Records kept | Entropy | First change at uniform enrollment |
|---|---|---|
| Direct reports on independently drawn trials | $H_3=h(a)+h(d)$ | $-\ln 3\,du$ |
| Joint reports from the same trial or 1993's count | $H_2=H(a,r,d)$ | $-\ln 2\,du$ |
| Full new book of 1993 at fixed priority | $H(a,b,c,d)$ | 0 |

The subscripts label the logarithm in the slope. On the original routes the distant pair gives the same first two tests. On the detour it is constant. Adding the two marginal entropies on a shared trial would double count some information.

## Two closed regions at fixed volume

Use only the **earlier** receipt reports at O, I, J and K to form the statistical tetrahedron. Write $A_I$ for the area of IJK, $A_O$ for OJK and $T$ for the sum on OIJ and OIK. Their squared disagreement ruler gives

$$
4A_I^2=bc+ra,\quad 4A_O^2=bc+rd,\quad
2T=\sqrt{p(1-p)}+\sqrt{q(1-q)},\quad p=b+d,\quad q=c+d,
\qquad 36V^2=(1-r)bc+rad .
$$

Cut off the corner at O by a parallel face, removing a similar tetrahedron of linear fraction $t$. On a second survey cut off I instead. At uniform weights $V_*=1/24$. Choose a reference cut $0<t_0<1$. Keep each remaining volume exactly $(1-t_0^3)V_*$ by using $t^3=1-(1-t_0^3)V_*/V$ where feasible. The first remaining boundary contains the full IJK face, a smaller parallel copy and fractions $1-t^2$ of the other faces. Thus

$$
B_+=(1+t^2)A_I+(1-t^2)(A_O+T),\qquad
B_-=(1+t^2)A_O+(1-t^2)(A_I+T).
$$

The two regions overlap. Their area sum $B$ counts two surveys. Their difference gives an exact test of the work measurement, since

$$
2(A_I+A_O)(B_+-B_-)=-t^2r(W-1).
$$

At uniform enrollment $dB=du/\sqrt3$ and $d(B_+-B_-)=-t_0^2\,dx/\sqrt3$. A rise in mean work shrinks one boundary relative to the other. The **sum** responds to the frequency of single jobs, which can change even at fixed mean work.

## What the balance proves

For every $3/4\le t_0<1$ and either $n=2,3$, the quantity

$$
F_n=H_n+\sqrt3\ln(n)\, B
$$

has a **strict local maximum** at uniform enrollment among all redistributions of the four preparations at those fixed volumes. The complete book fails stationarity with any nonzero area coefficient. The maximum for two surveys also does not imply separate stationarity. For example $d[h(d)+\sqrt3\ln(3)B_+]=(1-t_0^2)\ln(3)\,dx/2$.

**Proof.** Let $s=t_0^2$, $\mu=2(1-t_0^3)/(3t_0)$ and $\delta=\mu-(1-s)/2$. Expanding the volume gives $V/V_*=1-2u^2-x^2-y^2+O(3)$ and hence $t^2=s-\mu(2u^2+x^2+y^2)+O(3)$. The face expressions give

$$
B-B_*=\frac{u}{\sqrt3}+
\left(2\mu-\frac4{3\sqrt3}\right)u^2+
\left(\delta-\frac1{3\sqrt3}\right)x^2+
\left(\delta-\frac1{\sqrt3}\right)y^2+O(3).
$$

Here $O(3)$ starts at total degree three. Expanding the entropies after the linear terms in the table gives $-2u^2-x^2$ for the count and $-4(u^2+x^2)/3$ for the independent questions to second order. In both cases the linear terms cancel. Since $\delta\le\mu\le37/72<1/\sqrt3$, every quadratic coefficient is strictly negative. At $t_0=1/2$ the coefficient of $y^2$ is positive for both. A choice of surveyed region matters.

**Why no cut gives a global maximum.** Along $x=y=0$ choose $u>0$ so that $4u^2=t_0^3(2-t_0^3)$. This gives $V/V_*=1-t_0^3$ and $t=0$. Take a slightly smaller u at the end for a genuine positive cut. Here $B=\sqrt{2r-r^2}+1$, so the gain over the reference is at least $s+(u-4u^2/3)/\sqrt3$ by bounding the second derivative of the root on $1/2\le r\le1$.

For both entropies the change is at least $-(u+4u^2)\ln n$. For the count use $H_2=h(r)+(1-r)\ln 2$ and $\ln 2-h(1/2+u)\le4u^2\ln 2$, since the even powers in the deficit have positive coefficients and sum to $\ln 2$ at $u=1/2$. For the independent trials $H_3=2h(1/4-u/2)$. The magnitude of its negative second derivative increases with u. Thus the deficit from the tangent divided by $u^2$ increases up to $8\ln(4/3)<4\ln 3$ at the endpoint. Consequently

$$
(F_n-F_{n*})/\ln n\ \ge\ \sqrt3 s-16u^2/3
=s[\sqrt3-4t_0(2-t_0^3)/3]>0,
$$

since the maximum of $t_0(2-t_0^3)$ is $3/(2\sqrt[3]{2})$. Continuity gives the strict violation with positive t. For example at $t_0=3/4$, weights $(1,9,9,1)/20$ already raise $F_2$ from 2.60469 to 2.65751 and $F_3$ from 3.60509 to 3.98398.

## What remains physical

These are statistical areas. Neither coefficient is universal across the recorded questions. Even $\sqrt3\ln3$ differs from the [earlier coefficient at 1352](FIRST_SIGNS.md). The rule supplies the contacts. The laboratory chooses the questions, enrollment, cuts and ruler. The physical step needs an independently registered area and volume for the same source, a reason to select its entropy and an inertial reading. [The mean fall theorem](MEAN_FIELD.md) needs a different displaced survey and optical information. No Newton strength, delay or bending follows from this count alone.

Run **python3 -IBS job_count.py** here. The reader checks the plan digest, signed contacts, serial clearing totals, local challenges and both priorities. It tests derivatives numerically in 26 directions at four cuts and checks the distant enrollment example. The inequalities above supply the proof. With the reference dependencies **python3 -IB acquire_job_count.py** repeats all 128 branches in each traversal order and compares their books with the archive. The two traversals are reproducibility checks on the same experiments.
