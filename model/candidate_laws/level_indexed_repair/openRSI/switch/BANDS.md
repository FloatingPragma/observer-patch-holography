# How much can changing the relative clock units buy?

**2a and 2b · OW-27 · Bounded Level 202, q97, seed 1477.** Even if 5, 44 and 46 can change their relative units freely between releases, on **moved A alone** at least one of them has a longest receipt gap more than $1+2\sqrt6/3\simeq2.633$ times its shortest. The bound is sharp across the [eight continuations](../../experiments/tidal_shape/loops/HIDDEN.md) at observer 18’s receipt 57. If they want to keep that factor at or below $8/3$, the relative floor for 44 against 5 or 46 must rise by **more than 12.5%** from moved A to original B under ordinary priority.

## What the observers compare

Each reader uses every consecutive pair of its receipts after the cut. The wait to the first receipt is excluded. Require that durations in converted units come from a dating of the events in **each trial separately**, strictly respecting the local order and the order from each issue to its matched receipt. Any such assignment is allowed. Only the three readers have interval constraints. There is no assumption of repeatable flight times or a clock rule based on the payer.

Give reader $v$ on trial $i$ a positive floor $m_{vi}$ in that trial’s units. Require each of its gaps to lie in $[m_{vi},K m_{vi}]$. Bound the change of relative floors by $D\ge1$ for every ordered pair of readers and trials,
$$
 \frac{m_{ui}/m_{vi}}{m_{uj}/m_{vj}}\le D.
$$
One can change a trial’s overall unit without affecting this test. If each observer has an independently calibrated fixed local floor, $D$ limits the drift of their relative conversion factors. The floor can be latent, with no gap attaining it. Alternatively, **use the actual shortest gap in each book on each trial**. Then $K$ bounds the observed within-trial spread, and changes in the shortest local intervals themselves can contribute to $D$. Interpreting this second comparison as drift of conversion alone would require an independent check on the local minima.

For **either** definition there exist floors and a dating on all eight trials exactly when
$$
 \boxed{K>1+\sqrt{1+\max\{5/3,\,2/D\}}.}
$$
At $D=1$ this recovers the [common-band threshold](RATIOS.md#two-chains-give-the-lower-bound) $1+\sqrt3$. Allowing $D=6/5$ already gives the same threshold as free conversion. These are strict lower bounds. They constrain possible clocks on these records. The books supply order, leaving physical durations and the cause of any variation open.

## Where the two bounds come from

Write $x,y,z$ for the floors at 5, 44 and 46 within one trial and $q=\min(x,z)$. Use $v[j]$ for its receipt with lifetime credit $j$. The [replay](bands.py) checks two chains of strict comparisons under ordinary priority.

* On original B, $44[150]\prec5[254]\prec5[255]\prec46[188]\prec46[189]\prec44[151]$.
* On moved A, where one unit has moved from 46 to 14, $44[148]\prec46[184]\prec46[187]\prec5[256]\prec5[257]\prec5[258]\prec44[151]\prec44[152]\prec46[188]\prec46[189]\prec46[190]\prec5[259]$.

In moved A the three gaps at 44 from 148 to 151 enclose three at 46 and two at 5. Within the same chain, 46’s gap from 187 to 188 encloses two at 5 and one at 44, and 5’s gap from 258 to 259 encloses one at 44 and two at 46. Hence
$$
 3Ky>3z+2x\ge5q,\qquad Kz>2x+y,\qquad Kx>y+2z.
$$
The last two imply $Kq>2q+y$. Thus on moved A alone,
$$
 \frac5{3K} < \frac{y_A}{q_A} < K-2.
$$
Original B gives $Ky>x+z\ge2q$. Since $y/q=\max(y/x,y/z)$, the drift condition gives
$$
 \frac2K < \frac{y_B}{q_B} \le D\frac{y_A}{q_A} < D(K-2).
$$
This proves necessity, including the $8/3$ example. The lower bound needs only the two relative increases from moved A to original B. The construction below respects the full drift condition in both directions on every pair of trials.

## Why the bound is sharp

In this note write $K_0=1+2\sqrt6/3$ and $K_1=1+\sqrt3$. Let $h$ be the proposed threshold at the supplied $D$, so $K_0\le h\le K_1$. First allow ties on order comparisons. Use floors $x=z=1$ everywhere, $y=h-2$ for moved A under both priorities, and $y=2/h$ on the other six trials. The largest relative change is $2/[h(h-2)]$, between one and $D$.

The [exact check](bands.py) constructs two weak datings on each trial with the indicated bands. **Each reader’s first internal gap equals its lower endpoint** in both datings.

| Trials | Gaps at 5 and 46 | Gaps at 44 |
|---|---|---|
| Moved A, both priorities | $[1,K_0]$ | $[K_0-2,5/3]$ |
| Same two trials | $[1,K_1]$ | $[K_1-2,5/3]$ |
| Other six trials | $[1,K_0]$ | $[2/K_0,2]$ |
| Same six trials | $[1,K_0]$ | $[2/3,2]$ |

On moved A interpolate the two sets of dates linearly in $h$. Every order comparison survives. At 44 the band becomes $[h-2,5/3]$, sufficient because $h(h-2)\ge5/3$. On each other trial interpolate in **$2/h$** between $2/3$ and $2/K_0$. This gives $[2/h,2]$ at 44 and keeps the upper bound $K_0\le h$ at 5 and 46. Every first gap still attains its floor.

For strict order, the replay constructs an additional integer dating per trial with every dependency increment at least one, all selected gaps between 500 and 2600, and every first gap exactly 500. For any $K>h$ add this dating times $\epsilon=(K-h)/5200$ to the interpolated dates. Every minimum $m$ increases to $m+500\epsilon$, so the largest relative change becomes
$$
 \frac{2/h+500\epsilon}{h-2+500\epsilon}\le D.
$$
Each gap is at most $hm+2600\epsilon\le Km$ since every original $m>1/2$. This gives strict witnesses even with attained minima. If a reader uses the original latent floor, it too still works.

## Replay

Run **python3 -IBS bands.py**. It pins both archives and uses [the same reader](ratios.py) for the 78,080 entries and 2,314 internal gaps. To solve $t_v\ge t_u+w$ the replay raises a violated receiving date, using reverse edges for upper bounds. It checks the result against the original comparisons and gaps separately. Each integer pair $(a,b)$ represents $(a+b\sqrt6)/15$ in the three $K_0$ rows and $(a+b\sqrt3)/3$ in the $K_1$ row. All comparisons are exact.

[Removing any one reader](RATIOS.md#sharpness-on-all-eight-continuations) already lets any cap above two work with common latent bands. The extra restriction quantified here needs all three books. Whether independently calibrated clocks on these observers obey such bands remains an experimental question.
