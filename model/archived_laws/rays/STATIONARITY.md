# Does Rays fill the boundary?

[Archived law](README.md) · [Counting code](stationarity.py) · [Exact counts and checks](records/stock.json) · [Scorecard](SCORECARD.md)

**The entropy of a record and the logarithm of its exterior completion count balance to first order after conditioning on the total number of aligned crossings.** The unconditioned marked law misses this counting ceiling at all 2,080 nonempty local prefixes of the four programmes. Physical stationarity at fixed proper volume remains open.

## What is counted

Fix the screen, marks, questions, opening polarity assignments and active calibration. Each home keeps the paired words in its successive nonempty additions. A complete joint record is one distinct public book. Count a repeated delivery only once. Proposals, failed draws, the replay index and provisional A3 reports are outside this count. The programme fixes the delivered addresses independently of the realized signs.

For a specified inside reading $i$, let $d_i$ of the $Z$ books give that reading. For the full first addition the exterior consists of all remaining addresses. We use bits throughout. The [finite record bound](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2221-L2237) gives

$$
S(p)+K(p)=\log_2 Z-D_2(p\Vert d/Z),\qquad K(p)=\sum_i p_i\log_2 d_i .
$$

The maximum requires $p_i=d_i/Z$. The [A3 minimum](A3.md) compares the public readings with a stopped crossing reference. That reference assigns different weights to different books.

## Two choices of joint records

Let $R$ be the number of marked laps. Each lap starts with a fair sign. Merge repeats and antipodes, whose relative signs are forced. At each remaining crossing form the aligned product $B_j=s_js_{j+1}\operatorname{sgn}(a_j\cdot a_{j+1})$ from the signs and calibrated question directions. Let $F$ be the total number of these crossings and $m$ the number with $B_j=+1$. The $R$ first signs and $F$ products specify the book bijectively. By the [independent line calculation](A3.md) an individual book has probability

$$
2^{-R}q^m(1-q)^{F-m},\qquad q=\frac{1+1/\sqrt5}{2}.
$$

**All feasible books.** Under equal counting the free signs are independent fair signs. Every feasible reading of a given prefix has the same number of completions. Under Rays, correct for the known orientations and order the distinct visible sign positions along each lap. Two successive visible positions separated by $g$ free crossings have an aligned product with probability $q_g=(1+5^{-g/2})/2$ of being positive. Products over disjoint gaps are independent. Each lap's first visible sign is fair and independent of those products. The exact deficit in bits is therefore

$$
\log_2 Z-S-K=\sum_{\text{visible gaps }g}[1-h_2(q_g)],
$$

where $h_2$ is binary entropy. It is positive whenever the prefix exposes two different free sign positions on any one lap. A skipped middle sign still gives $q_2=3/5$. The prefix test counts distinct local views by home and addition, including overlapping views. It is an analytic prediction for each view of these programmes, independent of the measured value of $m$.

**Books at the measured total $m$.** Each home can compute this total on completing its book. The likelihood is now constant on $Z_m=2^R\binom Fm$ books. Thus $p_i=d_i/Z_m$ for **every fixed reading** on its support. Every normalized two-sided variation of these weights at fixed support has $\dot S+\dot K=0$ at this reference. This also holds with any common independent bias $0<q<1$. The equality alone cannot select Rays. Compare [the paper's histogram control](../../../paper/tex_fragments/OPENING_WEIGHTS.tex).

The count is retrospective. Neither conservation of $m$ by physical changes nor the ability to prepare this conditional distribution has been established. The four values below come from single indexed replays. Probability statements use the ideal independent proposals.

## A comparison at observer 0

Take the first adjacent free product available on observer 0's own additions, breaking ties by address. With this product as the inside, the remaining products and all starting signs are the exterior coordinates. At fixed $m$,

$$
d_+=2^R\binom{F-1}{m-1},\qquad d_-=2^R\binom{F-1}{m},\qquad x_*=\Pr(+\mid m)=m/F .
$$

As the plus probability $x$ changes at fixed counts, $S'(x_*)=-K'(x_*)=-\log_2[m/(F-m)]$. The code checks the strict deficit on both sides. Changing $m$ itself would change the set of completions.

| Homes | Programme | $R$ | $m/F$ | Prefixes at ceiling before conditioning | $K'(x_*)$ in bits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 23122631 | 12 | 22/36 | 0/120 | 0.652077 |
| 20 | 23122632 | 12 | 29/44 | 0/120 | 0.951090 |
| 80 | 23122631 | 42 | 110/152 | 0/920 | 1.389042 |
| 80 | 23122632 | 42 | 129/176 | 0/920 | 1.456638 |

**Keep the entire first addition.** Enumerate the sign strings on the three touched laps, group by visible signs and aligned count, then count the remaining laps by the binomial formula. The first programme gives 16 possible six-word readings. Eight have 755,884,953,600 completions each, eight have 1,187,819,212,800 each. Their ratio is $11/7$. The actual signs in sorted address order were `---++-`. Transferring probability from `+++++-` to `+++-+-`, with fixed questions and all six words read, gives

$$
\dot S=-\log_2(11/7),\qquad \dot K=+\log_2(11/7).
$$

These are slopes per unit of probability transferred. The selected pair illustrates a mathematical variation through the conditional reference. The code records the complete multiplicity histogram and a transfer for all four programmes.

## Which measurement would complete the physical argument?

The [stationarity theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2356-L2386) and [Lean implication](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L39-L53) require a saturated local bound on $S+\eta A$ along two-sided changes of a ball at **fixed proper volume**. A single positive gain $\eta$ must be calibrated in consistent units. A sufficient finite check on a measured region is $\log_2 d_i=\eta A_i+c+\lambda V_i$ up to controlled errors. In the [capacity bound](../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L95-L105) the log-probability error vanishes on the conditional support. The area error is unknown. Multiply bits and the gain by $\ln 2$ for the Lean convention.

If the displayed transfer represents an admissible change of such a ball at the same measured volume, the prediction is $\eta\dot A=+\log_2(11/7)$ in bits. An area estimate using only [addresses and the two relay orders](geometry/CAUSET.md) gives zero because those records are unchanged. This excludes that estimate for this proposed variation if admitted. Even a binary reader assigning two fixed areas to the product alone would need opposite differences at totals $m$ and $F-m$ if both tests applied at the same gain and volume.

Identify the ball and an admissible family of preparations, match volumes independently, and survey the boundary using readings sensitive to the changed signs. Calibrate the gain on another change and reserve the displayed transfer as a prediction. Establish coverage of the admitted variations. The [small-ball curvature and matter arguments](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2534) additionally need physical clocks and ranges, a first law for the same measured source, comparisons in the required frames and control of the small-ball limit. A causal embedding alone supplies none of these calibrations.

From the repository root, run `python -m model.archived_laws.rays.stationarity` and compare with [stock.json](records/stock.json).
