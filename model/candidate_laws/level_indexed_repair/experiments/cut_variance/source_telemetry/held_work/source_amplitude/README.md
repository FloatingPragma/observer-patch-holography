# Which boundary fluctuations add, and what can an observer measure?

On three bounded Level 202 openings, observers on two disjoint regions and their union counted the same source clearing at three closed boundaries. Under the even-parity exposure, the two regional counts are dependent, each has variance **1/2**, and their covariance is **zero**. The observers at the union independently measure variance **1**. This realizes variance addition in a common ticket unit on a directly observed composite. [Source-only receipts](disjoint.json) · [Replay](disjoint_cuts.py)

Observer 0 learns how many of two grants fell inside a five-home boundary. Observer 22 counts a different reading, payments from 11 after a query. On bounded Level 202 opening 1499, both readings respond to the way the source is prepared. At the comparison setting, the mean task count changes by **9/25** of its calibration span. The root-mean-square source fluctuation reaches **3/5** of its calibration value. The two other openings give zero calibration contrast on the same task instrument. [Native journal replay](verify.py) · [Receipts and exact means](readings.json)

## Two disjoint sources and a directly observed sum

**2a · Funding measurement. 2b · Agreement at a shared door.** Four grants are independently addressable to pairs (0,3), (2,9), (4,13), (6,1). Choose connected, disjoint regions A and B enclosing respectively 4 and 6, and 0 and 2. All four alternatives lie outside both. A has seven crossing doors, B has twenty, and their connected union has twenty-five. Each cohort separately counts outward minus inward paid tickets at its own boundary. At opening 1500 with no grant moved, A reads 23−21, B reads 43−41, and the union reads 63−59. Their shared door 15–30 carried two payments forward and one back. For example, 15 issued ticket (15,2,618) at its credit 1851 and 30 received it at its credit 1804. All three crossings are internal to the union.

| Equally weighted source settings | Covariance of regional counts | Variance measured at the union |
|---|---:|---:|
| All 16 settings, independent pairs | 0 | 1 |
| Eight settings with an even number of moves | 0 | 1 |
| Move corresponding switches in the two regions together | +1/2 | 2 |
| Move exactly one of each corresponding pair | −1/2 | 0 |

Each regional count has the same distribution in every row. Both regional counts read one in four of the eight even-parity settings. Under independence their individual frequencies predict two of eight. Thus the theorem's zero-covariance condition holds in an exposure with measurable dependence. The two controls retain both marginal variances and change the union's variance. The 48 native clearings cover all sixteen settings on all three openings. The menu weights are laboratory choices. These measurements establish additive funding and common component variance for these two regions. Identifying a gravitating collar defect at independently measured ordinary mass remains open. Run `python3 -I -S -B disjoint_cuts.py` for the [three-boundary comparison](disjoint_cuts.py). [Finite covariance theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean)

### Fixed variance, changing shared information

Let $X,Y$ be the two regional counts. Give each of the sixteen settings weight $(1+t s)/16$, where $s=+1$ for even $X+Y$ and $s=-1$ for odd, with $-1<t<1$. Both marginal distributions stay fixed. The covariance stays zero and the two regional variances and union variance stay at 1/2, 1/2 and 1. Yet the joint probability of a count pair divided by the product of its marginals is $1+t s$. Each parity has baseline weight 1/2. Thus the derivative of joint entropy minus the sum of marginal entropies, in nats per unit $t$, is $-\tfrac12\ln[(1+t)/(1-t)]$. At $t=1/2$ this is **−ln(3)/2**, and at $t=-1/2$ the sign reverses. The [replay](disjoint_cuts.py) checks the exact probability coefficients on all three openings.

A source assigned only the RMS of these counts has zero derivative here. If the joint count entropy is the physical regional entropy and the positive reference $t=1/2$ is stationary at fixed proper volume, an independent area measurement must give **η times its derivative equal to +ln(3)/2** in the exact balance. For a fixed, reset area instrument with one reading per clearing, its mean is affine in these exposure weights. Write its constant slope as a. With one positive calibration η and fixed proper volume throughout this family, the balance can hold at only one reference, t = tanh(η a). The two opposite signs therefore cannot both be equilibria of that same instrument. The physical entropy selection, proper-ball and area calibrations, fixed volume, equilibrium and ordinary-stress inventory remain open on these preparations. [Shared-record gravity theorem and its error allowances](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

Observers 15 and 30 can now [exchange the two counts](parity_report/README.md). For adjacent physical regions this gives a [prediction for the common face](interface/README.md). A [native boundary survey](boundary_survey/README.md) measures paths and exit doors on the same source clearings. On opening 1501, [both measurements also run in one history](parity_report/joint_survey/README.md), in either order. Two [matched regional comparisons](matched_regions/README.md) test which area and volume assignments could support the first law.

## The two measurements in the task experiment

**2a · Source and independent work reading. 2b · Agreement on paid events.** Each clearing admits four units. Two always go to 0 and 2. The other two can move from 4 to 13 and from 6 to 1. Choose the connected path 4–15–28–17–6 as the interior. The endpoints of its seven crossing doors match every outward and inward paid ticket through clearance. Their difference $Q$ is the enclosed funding. At this stage every working home again holds one unit. Observer 0 then receives the separate counts from 4 and 6, each carried by paid reports in the existing 32-unit query. Observers 10 and 11 defer service during the query. When they spend the retained receipts, 22 counts its matched tickets from 11. The same preparation with a blank, unfunded query yields zero tasks. [Apparatus, local clocks and native archives](../README.md)

| Opening 1499 | Neither grant moved | Only 4 moved | Only 6 moved | Both moved |
|---|---:|---:|---:|---:|
| Outward / inward tickets | 18 / 16 | 12 / 11 | 17 / 16 | 13 / 13 |
| Enclosed count $Q$, also reported to 0 | 2 | 1 | 1 | 0 |
| Observer 0's credit when both answers have arrived | 1947 | 1926 | 1951 | 1926 |
| Tasks received by 22 from 11 | 2 | 2 | 1 | 2 |

On 1499, observer 22 receives ticket (11, door 0, ordinal 648) at its own credit 1946 in every arm. It receives the next ticket at 1947 in three arms. The source counts are identical across the three openings. The four task counts at 22 are 1, 1, 2, 2 on 1500 and 2, 2, 2, 2 on 1501. The comparison uses the delayed mount so that the source clears before the task instruments are armed. [Bilateral task tickets](../readings.json)

## Two dependent readings whose variances add

Pool 0's source count $Q$ with 22's task count $T$ at the same preparation. At opening 1499 give the four arms equal weight. The two counts both equal one in 1/4 of the arms, while their separate frequencies multiply to 1/8. They are dependent. Yet their covariance is exactly zero. The variance of the arithmetic sum $Q+T$ is **11/16**, the sum of their respective variances **1/2** and **3/16**. Give equal weight only to settings 0 and 8 and the covariance becomes **+1/4**. For settings 8 and 12 it becomes **−1/4**.

This realizes the [two-reading variance criterion](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) on the archived records and the stated exposure weights. The sum is computed after the observers pool their books. Interpreting it as a physical additive source for gravity still requires a reading of that source and its normalization to ordinary mass and stress. The two measured variances differ, which also leaves the theorem's common per-atom variance premise open for this pair.

## A calibration that keeps the two switches independent

Let the two grants move independently with probabilities $p$ and $1-p$. Repeat the calculation with the probabilities exchanged and average the two **means** to cancel which mover is favored. In each product preparation the mean enclosed count is one, the variance is $2p(1-p)$, and the mean absolute deviation also equals $2p(1-p)$. Each of the four arms is a native recorded clearing. All probabilities and means below are exact reweightings of those arms. The frequencies are laboratory choices. A gravitational acceleration would need a separate calibration.

| Probability $p$ in the first preparation | Mean paid tasks at 22 on 1499, averaged over the two preparations | Task response above baseline, relative to calibration | RMS of $Q-1$, relative to calibration |
|---|---:|---:|---:|
| 0, baseline | 3/2 | 0 | 0 |
| 1/2, calibration | 7/4 | 1 | 1 |
| 1/10, comparison | 159/100 | 9/25 | 3/5 |

The comparison probability was selected for this reanalysis. The other openings are controls for sensitivity. Opening 1500 gives 3/2 mean tasks at all three probabilities after the swap. Opening 1501 gives two throughout. Both have the same nonzero source variance at $p=1/2$.

## Which one-exposure detectors does that comparison cover?

Let $d_0,d_4,d_8,d_{12}$ be the mean results of any fixed detector on the four arms. It can read the entire local history and use internal randomness with an arm-conditional law fixed across preparations. Set $x=4p(1-p)$. After the swap, settings 0 and 12 each have weight $x/4$ and the other two each have weight $1/2-x/4$. The detector mean is therefore affine in $x$. If it distinguishes the two calibration points, subtracting its baseline and dividing by its endpoint difference gives exactly $x$. The normalized RMS is $\sqrt{x}$. At $p=1/10$ these are 9/25 and 3/5.

An observer comparing many source records can calculate the RMS directly. A second question is whether a detector can produce a *single bit* whose chance of being one is that RMS.

## A detector that can ask again

Supply independent queries reset to the same opening, with fixed $p$ and an independent choice of the two mirrored menus on each query. The chance of receiving $Q$ different from one is $u=2p(1-p)$, the variance. All four arm probabilities are affine in $u$. Any fixed protocol reading at most $k$ arms has a mean polynomial of degree at most $k$ in $u$, even if it stops early or uses independent randomness. A polynomial agreeing with the RMS on an interval would have its square identically equal to $u$, impossible because a squared polynomial has even order at zero. This assumes the detector learns about $p$ only from the returned arms.

Give the observer one additional instruction. On query $k$, answer **one** if $Q$ differs from one. Otherwise stop and answer **zero** with independent probability $1/(2k)$, continuing if that auxiliary draw says so. The chance of still asking after $k$ queries is $(1-u)^k S_k$, where $S_k$ is the product of the first $k$ continuation probabilities. This product equals the central binomial coefficient divided by $4^k$. Its generating series is $(1-z)^{-1/2}$. Summing the chances of asking each query gives $1/\sqrt{u}$ expected source queries for $u>0$. Each such query succeeds with chance $u$, so the probability of answering one is exactly $\sqrt{u}$. At $u=0$ the observer eventually answers zero with probability one and the mean query count is infinite. This stopping rule is the square-root case of Mendo’s Bernoulli factory. [Algorithm 1 and its power-law specialization](https://arxiv.org/pdf/1612.08923#page=5)

Equivalently, prepare a fair walk from height one until it first hits zero at step $T$, and allow $N=(T+1)/2$ queries. Its generating function is $E[s^N]=1-\sqrt{1-s}$. Indeed the first-step equation for $F(z)=E[z^T]$ is $F=z(1+F^2)/2$, from the one downward step or the upward step followed by two independent descents. Drawing the whole walk in advance costs infinitely many auxiliary steps on average. The per-query stopping rule uses those odds as needed.

At $p=1/10$ the archived reports give $u=9/50$. The protocol's success probability is **0.424264069** to nine decimal places, with **2.357** source queries on average. Forcing a zero after 32 unsuccessful queries gives **0.424100731**. The error is at most the surviving probability $(1-u)^{32}S_{32}<0.000174$. These are predictions for supplied reset, exposure and stopping operations. Demonstrating physical coupling would require these or equivalent operations to arise in the observers' gravity apparatus. Run `python3 -I -S -B stopped_queries.py` for the [finite rational check](stopped_queries.py).

Across 243 clearings, [fifteen independent source combinations](scale_transfer/README.md) obey the variance composition rule at the 25-door boundary. Two enclosing boundaries reject transfer by a radius-only factor for their gross outward counts. At 15–30, [paid parity and witness reports](parity_report/recovery/README.md) determine how much common information recovers the two regional distributions. The regional funding counts and the fuller compact source journals have different recovery requirements. [Forward payment costs](interface/channel_area/README.md) realize the conditional entropy response for one specified code in the independent-block limit. A [released survey](matched_regions/active_range/README.md) can change who pays the observer on an identified clock entry with no new grant. The change depends on local service order.

## What remains open for excess gravity

The per-cut theorem assigns each layer a positive amplitude $\sqrt{V(M)}$, where $V$ is the collar-defect variance at ordinary mass $M$. Here the measured variable counts deposited tickets, its distribution comes from the source menu, and the cut has no proper-radius calibration. The same mean enclosed funding allows different source locations in individual trials. An independent mass inventory, an intrinsic overlap variance, and a proof connecting its amplitude to a light or motion reading at ordinary gravitational coupling would test the theorem's physical identification. These records give a gain-independent control for that test. They set no value for $a_0$. [Per-cut theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/PerCutCollarComposition.lean) · [OW-19 evidence](../../../../../openwave/GRAVITY.md)

Replay with `python3 -I -S -B verify.py` in this directory. The reader reuses the parent experiment's bilateral decoders on the original compressed journals, checks all twelve cut sums against the two reports, and reproduces the exact rational comparisons.
