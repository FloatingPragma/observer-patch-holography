# Which free clock could show these three sectors?

**2a · OW-03.** If the [two measured sets of return comparisons](README.md) date 5170's receipts as proposed, a single autonomous quantum clock can fit the sector readings on the 17 specified releases with **eight dimensions**, and needs at least eight. The smallest fit predicts a relative phase spacing of one eighth of a turn per local delay. It makes a testable prediction for an interval the comparisons leave open. A separate calibration of that interval by counting payments contradicts the fit in **every** dimension.

[Timing test and assumptions](README.md#which-timing-assumptions-matter) · [Installed sector convention](../../../../../../../../three_phase.py) · [Check the comparison data](read.py)

## The clock hypothesis

At observer 5170 the readings to reproduce are the successive sectors 0, 1, 2, 0, 1, 2 at credits 216 through 221. They are defined from the observer's own receipt count. Ask whether a free instrument shown only elapsed time could give the same readings. Use fresh copies for each stop, identically prepared at 216. No reset or intermediate observation of the instrument, arrival labels, stop ordinal or release label enters the evolution or the readout. Assume one finite-dimensional time-independent unitary evolution, one fixed three-outcome measurement, and exact answers. The calibrated delay L must represent the same evolution step across the copies.

In units of L, the gaps before and after the unmeasured interval are respectively

| Example | First two gaps | Last two gaps |
|---|---|---|
| 4947 | 1, 3 | 1, 3 |
| 4513 | 2, 3 | 2, 3 |
| 3142 | 3, 3 | 4, 3 |

The gap between 218 and 219 may vary by release. This is a fit to a restricted set of observations. It assumes no shared epoch between observers.

## Why eight and which phases?

Write U for evolution by L. Two states giving different certain sectors have orthogonal supports. The effect for one sector is identity on the first support and zero on the other. Every difference of dates for different sectors is therefore a shift that takes the initial support into an orthogonal space. This uses commutation of all elapsed-time evolutions and works also when we know only the difference.

From credit 216 to 217 or 218 the differences include 1, 2, 3, 4, 5, 6. From 219 to 221 on 3142 the difference is 7. Therefore the initial support and its first seven shifts are pairwise orthogonal. An initial state of rank r requires dimension at least $8r$.

At dimension eight the initial state has a unit vector v. The vectors $v,Uv,\ldots,U^7v$ are a basis. The next vector must be v up to phase by orthogonality to the other seven. Hence U has the eight equally spaced eighth roots of a common phase as eigenvalues. Only the differences of eigenphases are determined. No absolute energy or continuous frequency branch follows.

**Construction.** Advance once around eight orthogonal positions and read them as

| Position | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| Sector | 0 | 1 | 1 | 1 | 2 | 2 | 2 | 0 |

Take the date of 219 to be 8 on the first two groups and 15 on the third. All six outputs agree. A unitary with this action admits a time-independent generator by choosing eigenvalue arguments. A classical eight-position counter also works on these dates.

**Prediction for the withheld interval.** At dimension eight the first seven sector assignments above are necessary. The state at 219 lies in the span of positions 0 and 7. Its overlap with its own one-step shift vanishes by commutation, so it has only one nonzero component. The last two gaps 4, 3 force position 7, fixing the remaining label to 0. Gaps 1, 3 force position 0. Gaps 2, 3 allow either. One additional delay from sector 0 at 219 would therefore give **sector 0 on 3142 and sector 1 on 4947**. The two outcomes differ in relative phase in the eigenbasis of U while every eigenstate population stays fixed.

If the middle duration is an integer number of delays it must be congruent to **4**, **2 or 3**, and **1** modulo eight for the first, second and third groups respectively. Integer timing is an extra assumption. A free continuous generator can have additional recurrences.

## What can distinguish the explanations?

**Follow-up.** [One fixed binary question](BIT.md) that includes a joint arrival gives a consistent reading at both marks and both priorities on the stated domain.

* **An actual second question.** Grant one unit at 219 and ask if 4947 alone pays back first. The answer is no on 3142 and yes on 4947, at both priorities. These agree with the two different next-sector forecasts above if yes is read as 1. On the middle group yes selects the allowed position 0. This comparison was made after seeing the returns. Applying the same operation at 216 already gives different replies on 3142 and 4947, where the initial clock states must be identical. The grant also probes the route. It cannot be a fixed measurement of that clock alone. A separate isolated reading one delay after 219 remains an experiment.
* **A common middle gap fails.** If that gap equals g on all releases, 220 on 4947 and 219 on 4513 occur at the same elapsed time $5L+g$ with different sectors. This excludes any clock using the stated information alone.
* **The longer echo extension fails too.** Give every two transfers one L even through the middle interval. On 5403, 5172 and 4947 at $54L$ the three sectors differ, as in the [independent equal-exposure control](../../../../../../../../openRSI/thermal/shells/EXPOSURE_PAIR.md). A model receiving only elapsed time must err with probability at least 2/3 for an equal mix. A clock driven by actual receipts remains possible.
* **Readout errors.** Keep the proposed dates exact. If each stopped sector has error at most e, dimension d requires $d\ge8/(1+28e)$. For a pure component, two states aimed at different sectors with errors a and b have overlap at most $\sqrt{a}+\sqrt{b}$ by splitting on the first effect and its complement. The squared overlap averaged over a common decomposition of the initial state is therefore at most $4e$ for each of the seven shifts. Each component's eight-vector Gram matrix has trace 8 and rank at most d, so the trace of its square $\operatorname{tr}(G^2)$ is at least $64/d$. Its average is at most $8+56(4e)$. In particular a three-dimensional free clock needs worst error at least $5/84$. This bound does not cover uncertain elapsed times.

The dimension result is conditional on the clock and timing hypotheses. It does not turn an installed sector into a material oscillator or identify a particle's rest energy.
