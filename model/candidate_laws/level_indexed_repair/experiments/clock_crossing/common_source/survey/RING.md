# Can rounding hide the discrepancy?

**Level-indexed repair v0.1 · 2a and 2b · Complete Level 0.** The final law remains open. Ten readers compared first returns across the [same prepared release](README.md) on replicas. Every prediction in the [plan](RING_PLAN.md) held. Direct Euclidean travel fails a stronger test than the [eight-reader comparison](GEOMETRY.md). This result concerns a specific interpretation of a finite signal instrument. Ordinary forwarding on the measured network explains the reports.

## What the readers found

Use this order, selected from the calibration before opening 63455.

$$
 2,\ 7,\ 20,\ 23,\ 12,\ 3,\ 6,\ 21,\ 22,\ 13 .
$$

Read the first return of each mark at local credit 3, 6 or 9. Each ordered comparison crosses the two lanes. The reply came one, three or five groups later according to the shorter separation in the list, counting across the ends. Issues advanced by three times this number. Both intake priorities gave the same 150 answers each. [The direct reader](ring.py) uses the two registered columns and the reporting station's word. All ten readers had three working contacts.

### What follows if groups time a direct signal

Suppose a fixed point represents each station in some Euclidean space and the shortest return length in common time units is the Euclidean separation $R_{uv}$, absorbing the speed and factor two into the coordinates. Reader $u$ uses scale $s_u>0$. Allow arbitrary fixed nonnegative delays $a_u$ for reporting and $b_u$ for relaying. Test the duration

$$
 T_{uv}=R_{uv}+a_u+b_v .
$$

The delays need only be stable across partners for the particular mark and priority. The scales may also differ between tests. Let $A,B$ be upper bounds for $T_{uv}/s_u$ at readings one and three. Let $H$ be a lower bound at five, with $0<A\le B<H$. Then necessarily

$$
 3H^2\ \le\ 4(A^2+B^2).
$$

| Reading rule | $A,B,H$ | Left | Right |
|---|---|---:|---:|
| Round up to the containing group | $1,3,4$ | 48 | 40 |
| Round to the nearest group | $1.5,3.5,4.5$ | 60.75 | 58 |

Each rule makes an extra assumption about how the launch and arrival relate to the group boundaries. Two arbitrary readings inside their respective groups need not obey either rule.

**Proof.** Write $x_i$ for the five even stations in list order and $y_i$ for their opposites five steps away. Use the same letters for their positions. Put $d_i=x_i-y_i$, $S_i=(s_{x_i}+s_{y_i})/2$ and $W_i=(a_{x_i}+a_{y_i}+b_{x_i}+b_{y_i})/2$. Averaging the two opposite readings gives

$$
 \|d_i\|\ge H S_i-W_i .
$$

For $i\ne j$ the two crossed pairs $x_i,y_j$ and $y_i,x_j$ have the same reading. Each $i$ has two partners of each short kind. Average the two directions of both pairs and use the triangle inequality for the sum of their displacement vectors. With $C=A$ or $B$ as appropriate,

$$
 \|d_i+d_j\|\le (C S_i-W_i)+(C S_j-W_j).
$$

A positive term $C S_i-W_i$ is at most $(C/H)\|d_i\|$, since $W_i\ge0$. This bound also holds for a nonpositive term. At least one $\|d_i\|$ is positive. Otherwise $W_i\ge H S_i$ for every $i$, making every crossed upper bound negative.

Square and sum over unordered pairs. Use $(x+y)^2\le2(x^2+y^2)$ and the two partners per kind. Expansion of the left hand side gives

$$
 3\sum_i\|d_i\|^2+\left\|\sum_i d_i\right\|^2
 \le \frac{4(A^2+B^2)}{H^2}\sum_i\|d_i\|^2 .
$$

This proves the bound in every Euclidean dimension, including coincident positions.

## Exactly how much slack buys a flat explanation?

With symmetric interval error $e$ in local groups take $A=1+e$, $B=3+e$, $H=5-e$. Below one group the necessary condition becomes $35-62e-5e^2\le0$. The smallest possible error over all Euclidean dimensions and allowed delays is

$$
 e_*=(\sqrt{1136}-31)/5 \simeq 0.54092 .
$$

Here is a fit at equality. Give every station unit scale and no delays. Use $A,B,H$ at $e_*$. For list index $k=0,\ldots,9$ put $t=k\pi/5$ and take

$$
 \frac H2\left(\sqrt{1-w}\cos t,\sqrt{1-w}\sin t,
                \sqrt w\cos 3t,\sqrt w\sin 3t\right).
$$

Choose $w$ so $(1-w)(3-\sqrt5)/8+w(3+\sqrt5)/8=A^2/H^2$. The root lies between 0.54 and 0.55, so $1/10<A^2/H^2<1/8$ and $0<w<1$. Opposites are antipodal. For one step the squared separation is $A^2$ by the choice of $w$. For three steps the two sine squares trade places, giving $3H^2/4-A^2=B^2$. This attains the bound. The four coordinates show sharpness over unrestricted dimension. They carry no evidence of a fourth spatial dimension.

A second control needs no rounding. Place the stations one unit apart in order on a circle of circumference ten and allow travel only along the circle. Its shorter arcs give every group reading exactly in round-trip units. This also illustrates why a rejection of straight travel cannot establish curvature or a gravitational source.

## A stricter limit in three dimensions

The example uses four coordinates. In at most three Euclidean dimensions even **0.556 groups** of symmetric error is too little. Here is a bound that allows all the same delays and station scales.

Use $A=1.556,B=3.556,H=4.444$. No $d_i$ can vanish, since pairing a zero with a nonzero vector would give $\|d_j\|\le (C/H)\|d_j\|$. Normalize the five vectors to unit length and let $G$ be their Gram matrix. The crossed bound gives
$$
 G_{ij}\le 2(C/H)^2-1 .
$$
Indeed, after squaring, the coefficient of $(\|d_i\|^2+\|d_j\|^2)/(2\|d_i\|\|d_j\|)$ is $(C/H)^2-1<0$ and this ratio is at least one.

Replace the off-diagonal entries by those upper limits to form $M$, with values $\alpha$ for $A$ and $\beta$ for $B$. Each colour of pair forms a five-cycle. Put $\delta=1+2\alpha+2\beta$, the row sum. The entries of $S=M-G$ are nonnegative and its diagonal is zero. Since $\mathbf1^TG\mathbf1\ge0$, $\sum_{i<j} S_{ij}\le5\delta/2$.

In three dimensions or fewer the null space of $G$ contains a unit vector $z$ perpendicular to $\mathbf1$. For any pair $2z_i z_j\le3/5$. Indeed the other three coordinates have sum $-z_i-z_j$ and squared norm at least $(z_i+z_j)^2/3$. Consequently $z^TMz=z^TSz\le3\delta/2$.

On the same subspace the least eigenvalue of $M$ is
$$
 1+\tfrac{\sqrt5-1}{2}\alpha-\tfrac{\sqrt5+1}{2}\beta.
$$
To see this, order by the $\alpha$ cycle and apply $M$ to the four nonconstant fifth roots of unity modes. The two coefficients are $2\cos(2\pi/5)$ and $2\cos(4\pi/5)$ in either order. The displayed order gives the lower value since $\alpha<\beta$. It exceeds $3\delta/2$ even using $2.237$ as an upper bound on $\sqrt5$. This contradicts the required null vector. Smaller errors would satisfy the same loose bounds. This gives a lower bound, leaving the optimum in three dimensions open.

## A three-dimensional fit at 0.561

The minimum error in three dimensions is therefore in $(0.556,0.561]$. To verify the upper end, take the following five vectors in order of the $\alpha$ cycle (list positions 0, 4, 8, 2, 6).
$$
 (0,0,1000),\ (-556,0,-831),\ (925,-248,287),\
 (-945,158,287),\ (610,248,-753).
$$
Normalize each to unit length and multiply by $4.439/2$. Put its opposite at the negative point. Use unit scales and no delays. A numerical search suggested the points. The [check](ring.py) uses only integer dot products and squared bounds for every pair. This precision requirement concerns the ten group readings under the stated direct travel model.

## Where a group begins

If the reading $D$ represents $[D-\theta,D+1-\theta)$ with a common $0\le\theta\le1$, use $A=2-\theta$, $B=4-\theta$ and $H=5-\theta$. The margin $3H^2-4(A^2+B^2)$ is $-5+18\theta-5\theta^2$. The open upper endpoints exclude even equality. Thus $\theta\ge(9-\sqrt{56})/5$ fails in every Euclidean dimension. At $\theta=0$ the earlier four-coordinate example with $H=5$, $A=1.99$ and $B=\sqrt{3H^2/4-A^2}$ fits the three bands. The readings alone give no phase convention.

## A second test using the individual credits

This check followed inspection of the books. It uses no position of a mark within a physical tick. At every sender the five-step gap was **13 credits**. The two one-step gaps were distinct members of $\{1,2,3\}$. In each direction the three-step gap was six more than the one-step gap. Opposite senders had identical lists in the same cyclic direction. All statements held for each mark and each priority separately. Reversing priority can change the list.

Suppose each local credit labels a bin of duration between $0.99s_u$ and $1.01s_u$, with a fresh scale per station. The endpoints can lie anywhere in the bins. A gap of $q$ then allows any duration from $(q-1)0.99s_u$ to $(q+1)1.01s_u$. This is a separate clock hypothesis.

Repeat the proof with $H=12(0.99)$ and use the individual upper coefficient $C_{ij}=(q_{ij}+1)1.01$ from sender pair $i$ to pair $j$. The opposite senders agree, so the crossed bound has one term $C_{ij} S_i-W_i$ and one $C_{ji} S_j-W_j$. The two coefficients can differ. The coefficient of $\|d_i\|^2$ after squaring and summing is at most

$$
 \frac{2\sum_{j\ne i} C_{ij}^2}{H^2}
 \le \frac{2(3^2+4^2+9^2+10^2)(1.01)^2}{12^2(0.99)^2}<3 .
$$

Thus even allowing both endpoint phases to vary cannot recover direct Euclidean returns with that credit calibration. The one percent band is an assumed allowance. Clock stability remains unmeasured. A different rate variation, path-dependent waiting, a moving apparatus or the actual relaying rule can change the inference. The books alone do not select a proper clock.
