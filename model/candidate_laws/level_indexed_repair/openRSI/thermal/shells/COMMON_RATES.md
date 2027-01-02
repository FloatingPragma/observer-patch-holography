# One interval comparison at 4720 separates two clock calibrations

**2a and 2b · OW-26 and OW-27.** On release 3142 of the [joint preparation](NESTED_GAPS.md), observer 4720 marks receipts at local credits **332, 333 and 335**. Let P be the first interval and Q the second, spanning two receipt gaps. Both of the following clock families can reproduce the order of every receipt of 5170 and 4720 on all 520 informative releases.

| Hypothesis | Prediction at 4720 on 3142 |
|---|---|
| Both stations use the same decreasing or constant credit weights, including the same gain in comparison units, at any reach | $Q/P<4473/4552$ |
| Each chooses its own decreasing or constant weights, reaching at most seven contacts | $Q/P\ge37/24$ |

The first family requires Q shorter. The second requires Q longer. A threshold of $5/4$ separates the two even with relative error less than $7/67$ in each interval. A [binary transition test](#a-test-without-counting-phase-turns) also works with unknown local gain. We have the receipts. We lack that independent timing measurement.

[All payment chains](common_rates.json.gz) · [Acquisition](acquire_common_rates.py) · [Exact certificates](common_rates.py) · [Local reports](NESTED_GAPS.md) · [A different opening of the same patch](CREDIT_BALLS.md)

[Allowing a different fixed gain at each station](RELATIVE_GAIN.md) removes the simple reversal. Comparing 30Q with 41P still separates the two families.

## What the books supply

Start with bounded Level 202, opening 1477, placement zero, stock one, after joint clearance of 8,192 each at 732 and 2124. Release a single unit on a fresh copy at any worker except A = 5170 and B = 4720. Replaying the next door at every payer selects exactly 520 of 6,424 releases with at least two receipts at each station. All **229,132 payments** on these paths agree with native service under both priorities and traversals. With one or zero readings at a station a free offset always permits its placement, so the remaining releases cannot restrict the rates here.

Use distance in reciprocal worker contacts, excluding collection. A uniform ball $N_d$ at a station counts every original receipt of workers within distance d once in the chosen interval, excluding the opening receipt and including the closing one. The directed chain identifies the originals. The funded release itself contributes no receipt. This construction uses the workers' credit increments and their comparison after the fact. Distance here is a count of contacts. No metric distance or elapsed time has been assigned by the law.

At station U use weights $w_0>0$, $w_0\ge w_1\ge\cdots\ge w_R\ge w_{R+1}=0$ on individual credits at successive distances. Thus proposed durations are exactly the nonzero sums

$$
 \sum_{d=0}^R c_d N_d,\qquad c_d=w_d-w_{d+1}\ge0 .
$$

Include any fixed station conversion factor in its coefficients. Use the same coefficients across releases. Give each release an independent offset between A and B. The shared case requires identical coefficients at the two stations in these comparison units. Mere agreement on the shape up to an unknown relative gain is weaker.

## How far must the comparison reach?

| Releases tested | Independently weighted minimum reach | Shared minimum reach |
|---|---:|---:|
| [28 matching payer sequences](NESTED_GAPS.md) | 6 | 15 |
| All 520 | 7 | 15 |

On the 28 use $3N_6$ at A and $2N_5+N_6$ at B. We froze this proposal before the wider native check. It fails on exactly **4716, 5401 and 5632** of the 492 additional releases. Even refitting through six cannot fix the failure. On all 520 these two choices work.

* Use $7509N_7$ at A and $6297N_1+2110N_2+1086N_5+5136N_6$ at B.
* Use $N_{15}$ at both stations.

To check the bounds, let $a_i,b_j$ denote cumulative weighted totals at new receipts numbered from one. Add an offset to A. Each earlier $A_i<B_j$ sets an upper limit $b_j-a_i$ on the offset. Each later $A_s>B_t$ sets a lower limit $b_t-a_s$. A fit exists exactly when all paired differences on that release h obey

$$
 L(h,i,s,j,t)=a_s-a_i+b_j-b_t>0 .
$$

The minimum widths of the bounded offset intervals in the two examples are respectively 20,488 and 3 in their own units, both on 4716. The following integer combinations exclude shorter reaches. Each term lists a multiplier followed by the five arguments of L.

| Excluded | Terms |
|---|---|
| Independent through 5 on the 28 | 168 (3321,3,4,3,5), 434 (5393,1,5,1,6), 1303 (5873,4,5,4,6), 3230 (6114,4,2,4,3) |
| Independent through 6 on the 520 | 1226 (4716,3,4,3,5), 644 (5162,1,2,1,3), 1006 (5401,7,5,7,6), 603 (5632,7,2,7,3) |
| Shared through 14 on the 28 | 33638 (3321,3,4,3,5), 6034 (3894,6,1,6,2), 23390 (4085,3,4,3,4), 14306 (5628,1,5,1,6), 743 (5873,4,5,4,6) |

The [reader](common_rates.py) verifies both order comparisons in every term. Each sum has nonpositive coefficients on **every** allowed ball, testing the two stations separately for independent weights. It cannot be strictly positive.

## A prediction from three other releases

At B, P and Q run from the third new receipt to the fourth and from the fourth to the sixth. On 3142 their positions are 68, 210, 284. Uniform counts through seven contacts are

| Radius | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P | 1 | 4 | 9 | 16 | 26 | 34 | 41 | 48 |
| Q | 2 | 8 | 21 | 39 | 55 | 65 | 71 | 74 |

The least ratio is $74/48$. Every nonnegative combination preserves that lower bound. For shared weights, check each of the 101 uniform balls from zero through the farthest worker. On 3142 their counts obey

$$
\begin{aligned}
 8946P-9104Q\ \ge{}&14119 L(4716,3,4,3,5)\\
 &+4699 L(5628,1,5,1,6)\\
 &+4422 L(5632,7,5,7,6).
\end{aligned}
$$

Linearity transfers this inequality to every shared profile. Strict order on just those three **other** releases makes the right side positive. The upper bound is sharp. The shared choice $198N_2+118N_3+116N_6+133N_{21}$ attains equality with all offset windows nonnegative. Adding any positive multiple of $N_{15}$ makes every comparison strict while approaching the bound as the addition tends to zero.

Now repeat the identical local comparison on **5873**. Every ball gives $22Q\ge31P$ there. The uniform ball through 15 attains equality. Thus every fitting shared profile reverses the interval ranking between two releases where **all of B's own postings and deliveries agree**, even through credit 335 and beyond. An instrument restricted to those inputs cannot produce that reversal.

At A there is an earlier obstruction. Compare credits 216 to 217 and 217 to 218. The pairs of counts at radii zero through three are (1,1), (5,2), (14,2), (24,2) on 5873 and (1,1), (3,4), (5,6), (6,6) on 3142. With more reach only the first count on 5873 can increase, up to 38. Every profile with $w_1>0$ forces the first interval longer on 5873 and at most as long on 3142. The verdict still differs if each trial has an arbitrary positive overall gain. At credit 217 the radius-15 first counts are already 38 versus 6. A's input and its payment to 4945 agree. A rule acting on that input alone cannot select a different payment. The pooled clocks remain retrospective.

Two further checks at A use successive **intervals** of specified lengths. On 4941 use positions 37, 137, 247, spanning three then two gaps. Every profile through seven requires first over second at least $63/53$. Uniform fifteen gives $10/11$. On 4290 use positions 46, 364, 378, one gap each. Through seven the ratio is at most 6 while uniform fifteen gives $269/14$. Comparing the first with eleven times the second tolerates relative errors below $115/423$ on each. These comparisons were selected after reading the paths.

## A test without counting phase turns

Can B use a microscopic reading to decide the clock question? Here is a conditional prediction on the **same** 3142 protocol. As in the [transition scan](TURN_SCAN.md), suppose one can gate a two-level transition on a chosen interval while leaving the payments and durations unchanged. Require a stable positive response per unit duration within each trial. The response may change between trials. Reset to an equal superposition and measure return to that preparation. The assumed amplitudes acquire a relative phase $s z$, where z denotes the unwrapped angle at unit setting. The return probability is $|(1+\exp(isz))/2|^2$.

Randomize independently between gating on P with multiplier 4, 5 or 6 and gating on Q with multiplier 4. In every arm choose s with density $\exp(-s)$ on the positive half-line. Record the setting and one return bit. Write $p(nP)$ for the resulting return fraction in expectation. For fixed unit angle $z$ including the multiplier, integration gives

$$
 f(z)=\tfrac12\left(1+\operatorname{Re}\frac1{1-iz}\right)
     =\tfrac12\left(1+\frac1{1+z^2}\right).
$$

Let $x>0$ be the unit angle on P before multiplication. The observed reference contrast is $D=p(4P)-p(6P)>0$. The signed comparison $H=p(4Q)-p(5P)$ obeys

$$
 \text{shared weights:}\quad H>\frac9{20}D,\qquad
 \text{independent through seven:}\quad H<-\frac{44}{125}D .
$$

Indeed $4Q<4P$ for shared weights, while $4Q>6P$ through seven. The ratios of the two successive drops at $4x,5x,6x$ to the full drop are

$$
 \frac9{20}\frac{1+36x^2}{1+25x^2},\qquad
 \frac{11}{20}\frac{1+16x^2}{1+25x^2}.
$$

The first exceeds $9/20$ and the second exceeds $44/125$. These inequalities survive averaging over arbitrary fluctuations in x with the same trial distribution in every arm. On 5873 both families instead require $4Q\ge(62/11)P>5P$, so H is negative. This control tests the same gate on identical private inputs. A response using only the number of receipts has $Q=2P$ on both. It agrees with the negative sign but fails the shared reversal.

Use uncertainty intervals for the four probabilities and propagate their endpoints through H and D. If the intervals cannot separate the predictions, keep both. There is no uniform nonzero lower bound on D. Capping the ideal draw at S changes each probability by at most $\exp(-S)$. Discrete setting errors require an additional calibration or a bound on the angle. Ordinary service has supplied neither this free transition nor an independently calibrated clock. These are predictions conditional on an apparatus. No phase measurement, source identification, spatial metric or gravitational strength follows from these order checks alone.

Run **python3 -IBS common_rates.py** for the path, radius, timing and transition bounds. Run **python3 -IB acquire_common_rates.py** in the model environment to compare all 520 chains against service.
