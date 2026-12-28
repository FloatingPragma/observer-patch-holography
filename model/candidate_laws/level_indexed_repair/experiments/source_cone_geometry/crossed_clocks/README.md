# Which paid signal reaches observer 66 first?

On bounded Level 202 opening 1500, three observers issue particular tickets at the same readings of **their own clocks** in all eight source placements. Observer 66 records them in one order on seven placements and in the reverse order on placement 11. Changing the way 66 numbers successive receipts cannot reverse their order. A second receiver, 68, sees regular spacing on placement 11. These comparisons establish a change in which payer 66 hears first. The records still permit differences in local processing time. [Enrollment](PLAN.md) · [Matched tickets](crossed-clocks.json)

| Payer and ticket to 66 | Local reading at issue | Receipt at 66, other seven placements | Receipt at 66, placement 11 |
|---|---:|---:|---:|
| 43, ticket 658 | 1969 | 1965 | 1967 |
| 95, ticket 662 | 1981 | 1966 | 1966 |
| 45, ticket 647 | 1936 | 1967 | 1965 |

**2a · What the clocks read.** The source is the existing four-grant placement, followed by the same 11-at-26 and 10-at-144 active probe. The marks-enabled and reporter-disabled controls give identical matched ticket dates and entries on every tested door. On placement 11 the seventh through ninth fresh tickets from 45 to 66 are issued three credits apart. Their receipt gaps are three credits and then one. On 45’s other doors, the corresponding issue gaps are also three and three. Receiver 68 measures gaps of three and three, and receiver 26 measures four and three. These are different paid tickets on each door. On four other placements 26 receives only eight tickets. On held opening 1501 the same three ranks at both 66 and 68 are regularly spaced at every placement. Observer 43 issues only six tickets to 66 on held placement 11, so the discovery opening’s seventh-ticket comparison cannot be repeated there. [Preparation and source control](../../cut_variance/entropy_volume/material_probe/README.md) · [Previous two-clock interval](../../cut_variance/entropy_volume/clock_decision/README.md)

**2b · What receipt order can determine.** As enrolled, the two shortest alternating emitter–receiver circuits through 45→66 are 45–66–43–24–13–26 and 45–66–95–128–99–68. Every directed door has matched payments on every placement. Neither circuit has even one choice of six tickets in strict cyclic order, in either direction, using local journal entries or credit clocks. The existing acyclicity of the graph formed by identifying payment with receipt explains this result. With completely free monotone observer calibrations, order alone still allows a stationary flat reconstruction. [Finite construction](../../third_direction/README.md) · [Causal order on these same records](../pulse_diamond/README.md)

### A test using receipt order alone

This additional analysis asks whether **only 66’s clock** could account for the complete merged train when each emitter has its own constant tick duration and each directed door has a fixed delay. All rates are positive and independently chosen. Origins and delays are free. We use every pair of senders to 66 on every placement. No value from 66’s clock enters the calculation; its journal orders the receipts.

Suppose a credit label at emission permits an unknown time anywhere in a window of width *w* measured in that emitter’s own credits. For example, *w* = 0 treats the issue as exactly dated, and *w* = 1 allows it anywhere in the printed tick. On placement 11, the orders from 43 and 95 alone require **w > 2/5**. At any smaller width, some variation in sender rates, delays or processing is necessary. Both clocks may have any constant offsets and rates. The result uses no interpretation of the doors as rays in a metric.

To check the bound directly, write *r* for the duration of a tick of 43 in units of 95’s ticks. Observer 66 receives 43’s issue at 1963 before 95’s issue at 1975. It also receives 95’s issues at 1981 and 1967 before 43’s issues at 1969 and 1953, respectively. Combining the first inequality with each of the others cancels the unknown time origin and the two constant delays. This gives

\[
(1+r)w>6-6r,\qquad (1+r)w>10r-8.
\]

The first lower bound on *w* decreases and the second increases. They meet at *r* = 7/8 and *w* = 2/5. All other inequalities from these two complete trains permit widths arbitrarily close above 2/5. In general two opposite order comparisons for issue labels *(a,b)* and *(c,d)* give the lower bound \(w>\lambda(a-c)+(1-\lambda)(d-b)\), with \(\lambda=r/(1+r)\). Eliminating the shared offset amounts to taking every such bound. The replay minimizes their upper envelope exactly over the closed unit interval to obtain the infimum. A zero infimum alone does not establish a strict fit at width zero. [Exact calculation](read.py)

For 43 and 95 the width infimum is zero on the seven other placements of opening 1500. On held opening 1501 it is zero on placement 11, and 2/11 on placements 14 and 15. Other emitter pairs can have positive bounds too. The joint results for all three pairs are archived. The early discovery and subsequent choice of an affine-clock comparison make these finite, exploratory results; the held opening supplies no universal placement-11 effect. [All placements](crossed-clocks.json)

**A competing account at one-tick resolution.** One set of three emitter rates and offsets per opening reproduces the complete three-payer receipt order on **all eight** of that opening’s placements if each emission may fall within one credit. The replay constructs a strictly ordered list of arrival times inside the corresponding windows with exact rational arithmetic. The placement may change the position of an issue within its printed tick and the receiver’s clock may be nonlinear. The constants were fitted within each opening. They give an existence proof for this comparison. Choosing any constant positive flight delay and absorbing it in the emitter origin gives the same receipt order. This witness covers the incoming orders at 66; it does not jointly calibrate the entire network or fit 66 with an affine clock. A separately calibrated local departure or reception phase on the same tickets could discriminate the accounts. Source strength, area response and gravity grades receive no new calibration here.

From this directory run `python3 -I -S -B read.py`. It decodes both archived openings and verifies the committed receipt.
