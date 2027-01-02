# Can all three observers replace a change by one steady source?

**2a and 2b · OW-26 and OW-27.** The [single receiver test](JOIN.md) leaves a possible escape. Perhaps one could choose a different effective supply or common gain for the joined interval. A comparison with **both** receivers excludes this within the [stationary rate model](PREDICTIONS.md). In fact, if the two rates bound all the intermediate rates, the two predicted clock comparisons determine the fraction of reference duration spent at each rate. They leave the order open.

[Replay](join.py) · [Native records](join.json.gz) · [Optical test](OPTICS.md)

## A shared cut for three workers

On the [switch experiment](JOIN.md) use the descending intake priority with high supply first. This is a retrospective choice. Consider the 81 choices of a central launch n from 2,360 through 2,440. From that launch on 1 to 2, count back 336 and forward 357. Relay all three originals on the same outward paths. Ask whether the two adjacent intervals at **each of 1, 32 and 33** have both the expected number of postings and the expected pair of advances in the reports of 0 and 11.

Only **2,404** passes. The ascending priority and both reversed supplies have no such launch in the scan. Unlike the cut at 2,406 for 32 alone, this choice lets us read six adjoining blocks on either side at all three workers. From the central launch take $2404-336j$ and $2404+357j$ for $j=0,\ldots,6$.

| Local record per block | Before the central cut | After |
|---|---|---|
| Report advances at all three | 897, 834 | 849, 849 |
| Each signed contact at 1 | 336 | 357 |
| Each issue and each incoming type at 32 | 126 and 189 | 126 and 189 |
| Each issue and each incoming type at 33 | 128 and 192 | 130 and 195 |

The replay checks each type and both advances separately. At 32 the two ages at the central cut are 2 and 3 local postings. At the next cut both are 1. The change leaves information in the records. Matching the totals **does not** certify stationary exposure through this change.

## What two independent timers would distinguish

Suppose the squared normalized ratios on each piece satisfy $R_i(s)^2=1+\rho_i s$ as in the power result. Require the same baseline gains across pieces and additive durations at all three observers. Applying these hypotheses to pieces touching a switch is an extra test. A transient response could defeat it.

Write $X=R_{32}$ and $Y=R_{33}$. On one steady setting with positive rates,

$$
Y=g(X)=\sqrt{1-d+d X^2},\qquad d=48/65 .
$$

This relation is necessary even if a putative new stationary mass has no assigned supply. In the [same fixed band](OPTICS.md) the ratio of the changes of the squared normalized rates is fixed by the zero-supply optics for any mass. The equation includes the unchanged mass by continuity.

On a concatenation, X and Y are the averages of the individual ratios with **the same weights**, the fractions of observer 1's total proper duration. This follows by adding the durations separately before forming each ratio to 1. Let the two resulting ratios be $\bar X,\bar Y$. Since

$$
g''(X)=d(1-d)/g(X)^3>0,
$$

every mixture of distinct rates with positive weights gives **$\bar Y>g(\bar X)$**. No single stationary mass at those radii can give both joined ratios with those gains. The result survives any common positive duration multiplier on each piece. A time-dependent description is allowed.

For example, when 1's duration is proportional to H on both sides, the reference fraction on high is $336/(336+357)=16/33$. The two independent inferences of a constant supply would differ by

$$
0.000181 < \frac{\bar Y^2-1}{16/65}-\frac{\bar X^2-1}{1/3}
<0.000182 .
$$

The [reader](join.py) brackets the radicals by rationals. With no lower bound on either duration fraction the gap can approach zero. A finite resolution test needs errors smaller than the predicted separation.

## What a mixed record can identify

If all pieces have supplies between zero and 3/16, put $X_h=\sqrt{17/16}$ and $Y_h=\sqrt{68/65}$. Strict convexity also gives the sharp upper bound

$$
\bar Y\le 1+(\bar X-1)\frac{Y_h-1}{X_h-1}.
$$

Equality requires every positive-duration piece to use an endpoint. Conversely every such mixture attains equality and has high fraction $(\bar X-1)/(X_h-1)$. This identifies the fraction without assuming a duration price for one posting. It cannot recover which rate came first. For that question the ordered reports matter. The actual acquisitions supply counts, order and carried advances. Measuring independent durations or closing their physical implication on this history remains open.
