# Which interval prediction survives an unknown relative gain?

**2a and 2b · OW-26 and OW-27.** On the [same 520 releases](COMMON_RATES.md), let the two stations weight receipts by the same function of contact distance, allowing any fixed relative gain. At observer B = 4720 measure P from local credit 332 to 333 and Q from 333 to 335. At A = 5170 keep the same six marked receipts on the two test releases. Both receivers have [identical private histories including every delivery](NESTED_GAPS.md) across these releases.

| Timing hypothesis | Release 3142 | Release 5873 |
|---|---:|---:|
| Same shape and gain | $Q/P<4473/4552$ | $Q/P\ge31/22$ |
| Same shape, arbitrary fixed relative gain | $Q/P<4/3$ | $Q/P\ge31/22$ |
| Independent shapes through seven contacts | $Q/P\ge37/24$ | $Q/P\ge31/22$ |

**Compare 30Q with 41P.** Every common shape predicts a change from smaller to larger. Separate short profiles predict larger twice. Relative errors below $1/81$ on each measured interval preserve these answers since the largest possible ratio distortion is then less than $41/40$. A [binary test](#a-local-transition-reading) needs no phase count.

[Exact replay](relative_gain.py) · [All paths](common_rates.json.gz) · [Acquisition and clock family](COMMON_RATES.md#what-the-books-supply)

## What changes with one percent?

Use bounded Level 202, opening 1477, placement zero, stock one. After joint clearance of 8,192 each at 732 and 2124 use a fresh copy for each single-unit grant. In the [notation of the order test](COMMON_RATES.md#how-far-must-the-comparison-reach), use one fixed nonzero linear combination of uniform ball counts $N_d$ with nonnegative coefficients at each station. For the common shape require proportional coefficient lists. Multiply the list at A by $r>0$ relative to B and permit a fresh affine offset per release. This leaves both the shape and the relative gain to be constrained by comparisons.

The shape $7N_3+N_5+5N_6+5N_{21}$ with $r=101/100$ fits **all 520**. The smallest finite width of an offset interval is $137/100$, on 5628. On 3142 it gives $Q/P=1063/1061$ and on 5873 it gives $55/29$. Both exceed one. Thus the earlier simple reversal needs the equal-gain hypothesis. An unconstrained relative calibration can remove it even with common shape.

## Two releases constrain a third

Let $L(h,i,s,j,t)$ be the strictly positive difference required by the [two receipt comparisons](COMMON_RATES.md#how-far-must-the-comparison-reach) on release h. With the unscaled readings a at A and b at B this is $r(a_s-a_i)+b_j-b_t$. Write

$$
 E=L(4716,3,4,3,5),\qquad G=L(5632,7,5,7,6),\qquad H=L(5632,7,2,7,3).
$$

On **3142** form $D=4P-3Q$. For each uniform ball of radius zero through 100, the farthest worker distance, the following hold.

| Relative gain | Inequality |
|---|---|
| $0<r\le28/25$ | $23E+3G+8H\le5D$ |
| $r\ge28/25$ | $4E+10H\le D$ |

The [reader](relative_gain.py) checks the first at zero and $28/25$, the second at $28/25$ and on the coefficient of r. Every expression is affine in r. Both inequalities pass to nonnegative sums of the ball counts. Since the orders on 4716 and 5632 require $E,G,H>0$, either inequality forces $D>0$. The 5873 lower bound holds on every ball separately. This test was chosen after reading the paths. The proof uses no duration or fitted offset on either test release.

## Exactly fourteen contacts are needed for a common shape

Restrict the balls to radii at most thirteen. On these balls $E\le0$ for $0<r\le28/25$. For larger r,

$$
 E+H+L(5636,6,1,6,2)\le0 .
$$

Use the same endpoint and slope check. Either case contradicts the required strict comparisons. The shape $N_6+3N_{14}$ with $r=27/25$ fits every release, with smallest finite width $96/25$ on 4716. The minimum reach on this panel is therefore **7** with independent profiles, **14** with shared shape, **15** with shared shape and gain. These are distances over which books have to be pooled in these particular comparisons. They give no radius in physical units.

## A local transition reading

Assume the independently randomized [two-level scan](COMMON_RATES.md#a-test-without-counting-phase-turns) at B. Change only the interval and multiplier menu to $40P,41P,42P,30Q$. For each return probability p, the setting average at positive unscaled angle x and multiplier n is

$$
 f(nx)=\tfrac12(1+(1+n^2x^2)^{-1}).
$$

Take $J=p(30Q)-p(41P)$ and $V=p(40P)-p(42P)$. Positive response gives $V>0$. On 3142 every common shape predicts $J>12V/25$, and every short independent profile predicts $J<-12V/25$. On 5873 both predict $J<-12V/25$.

Indeed $30Q<40P$ in the first case and $30Q>42P$ in all the others. The first and second successive drops at $40x,41x,42x$ as fractions of the full drop are bounded below by $81/164$ and $(83/164)(1600/1681)$ respectively, both greater than $12/25$. This follows by subtracting the displayed fractions. Averaging retains the bounds with matched preparation and setting-independent gain fluctuations. Even a strictly decreasing response other than f would give the **sign** under a common calibration across the four arms. The numerical margins use f.

An apparatus reacting only to B's unchanged sequence of postings and deliveries with the same private randomness distribution cannot produce a sign change. The two timing hypotheses are retrospective comparisons. Their physical use requires an additional local reading sensitive to the intervening activity. No such reading appears in these histories. A verified source-to-clock relation, a 3+1 dimensional interpretation and a derivation of this detector response are still open.

Run **python3 -IBS relative_gain.py** for the two inequalities, the reach obstruction, the fitting controls and the transition bounds.
