# A measured variance per unit of work

**OW-19 · 2a and 2b · bounded Level 202 opening 1486.** The [signed collector readings](IMBALANCE.md) give an exact example of four scalar contributions with a common positive variance and zero pairwise covariance. The observers can also measure a related quantity without choosing a prior or randomizing the funding. These tests establish a statistical premise for a candidate source. They do not establish that the source gravitates.

[Native records](central.json.gz) · [Acquisition](acquire_central.py) · [Replay](central.py) · [Finite variance theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean)

## The measurement

Start at clearance. Each of 21, 38, 10 and 3 has one collecting door. At these four workers admit a total of n units. The workers can independently check their allocation by subtracting new receipts from new issues through the next clearance. The only two leaves, 19 and 40, each subtract issues through collecting door 1 from those through collecting door 0. Let X be this pair of differences. Use each observer's own signed book, with supplied admission and clearance cuts. The collectors have no receiving books. Neither sponsor labels nor a shared time go into X.

**First prediction.** For up to three units, the squared length of X counts units reaching either leaf's collecting doors, on **each trial**. With distinct donors this holds for all four. It follows that over an arbitrary sequence of these releases the squared lengths sum to one fifth of the admitted work, up to a bounded correction at the two ends. On a return to the same set of doors the correction vanishes.

**Second prediction.** For one unit at each of four distinct donors, make four successive releases in any fixed order. Use the two complete single-donor cycles as the sample space, with equal weight on their 2,080 cleared starting reports. Add the two components of each release, or subtract one from the other using the same convention throughout. The four answers have covariance matrix $I_4/5$. In particular, on this sample space arbitrary disjoint subsets of the **same four contributions** add in variance. The signs are measured by separate observers. No random signs are supplied.

## Why the coefficient is one fifth

Count one on collection at either leaf, zero on every other collection. At each working home solve for the value equal to the mean on its three destinations. This is a finite flux calculation. No ticket is sent at random. Multiplying by five gives the following integers.

| Home | 19 | 8 | 21 | 38 | 23 | 10 | 3 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Value H | 4 | 2 | 1 | 1 | 2 | 1 | 1 | 4 |

The values are unique since a maximum difference would propagate to a collector with difference zero. They are also obtained without a choice of orientation. Writing the unscaled values at a leaf, its neighbour and a donor as a, b and c gives $3a=2+b$, $3b=a+2c$, $3c=b+c$. Thus $c=1/5$.

For each worker take its next outgoing door h and sum $H(\text{sender})-H(\text{destination})$ over doors 0 through $h-1$. Sum these partial turns over workers to get $\Phi$. Each full turn contributes zero. Every payment adds exactly its own difference to $\Phi$, even on wrapping. Between clearances all internal payments cancel after accounting for local funding. If m is the number of monitored exits,
$$
 5m=n+\Phi_{\rm start}-\Phi_{\rm end}.
$$
Next doors can be inferred from previous issues. On the 2,080 cleared reports $-11\le\Phi\le1$. This correction, including its sign, is fixed before the measurements of X.

## Why no leaf pays twice at low dose

Consider one leaf. Let l count its payments to collection, r its returns to its neighbour, and a the number of payments it receives from that neighbour. Then $a=l+r$. The neighbour is unfunded and needs at least $3a-2$ issues to visit the leaf a times if $a\ge1$. Its other two neighbours are donors. Each donor sends to this neighbour at most once more than its own payments to its collector by cyclic order. If those two donors together pay d units to collection, then
$$
 3(l+r)-2\le r+2+d,\qquad n\ge l+d\ge 4l+2r-4 .
$$
Two exits at a leaf therefore require at least four admissions. At most one exit per leaf gives $m=\|X\|^2$. For distinct donors no worker can issue four times. The first such worker could have received at most once from each working neighbour, and its funding fits within the number of collecting doors. Each unfunded leaf then receives at most once.

## No choice of initial phase

Each leaf's difference telescopes as the change of the indicator “next door is 1”. For t consecutive cleared releases with no double exit, even with allocations based on earlier results, let V be the **sum of the two population variances** over the t releases. Then
$$
 V=\frac{\sum n_j}{5t}+\frac{\Phi_0-\Phi_t}{5t}
       -\frac{\|\sum X_j\|^2}{t^2},\qquad
 \left| V-\frac{\sum n_j}{5t}\right|\le\frac{12}{5t}+\frac{2}{t^2}.
$$
This is a trace, so no cross term between the two observers is being assumed away. For example, repeating any single grant three times per clearance and following a whole period gives $3/5$. The end correction is necessary for an open record. A variance across successive releases need not equal the variance of the cumulative signed count, which stays bounded.

## Four separate scalar contributions

Here the starting ensemble matters. The [door comparison](../phase_marks/DOORS.md) identifies each cleared report with a forest of last payments and shows that each release translates this finite set. The uniform ensemble is preserved. In a sequence with distinct donors, condition on which releases pay out at which leaf, keeping the signs hidden. At a leaf which pays out, toggle its initial next door between 0 and 1. This leaves the rest of the path and all other readings in X unchanged, and reverses just the one sign.

Why is the toggle legal? The leaf pays once and sends nothing back to its neighbour. The neighbour can have received at most twice, once from each other neighbour. Its **previous** door therefore cannot point to the leaf, since this would require three new issues to reach the leaf. Changing the previous door of the leaf to its working neighbour cannot form a cycle. Replacing it by a collector door is always safe. These toggles commute on different paying leaves. The uniform distribution on cleared reports consequently gives equal weights to the sign choices conditional on the monitored hits. This concerns the projected door reports and imposes no equality on earlier histories.

Each release has zero mean. Its expected square is the chance of one monitored exit, exactly $1/5$ by the flux identity and stationarity. Two different releases cannot use the same leaf, and the toggle kills their cross moment. This proves the covariance claim without independence. Indeed three of the four releases can never all give nonzero readings. The argument applies on other finite three-door networks with a uniform invariant ensemble of all previous-door forests, simple reciprocal working contacts, unfunded leaves with two collector doors, unfunded leaf neighbours and funding at most the collector count per worker. In that case the per-unit values are the corresponding harmonic weights, which need not coincide.

This verifies the statistical hypotheses of the [atomic variance lemma](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) for four sequential admissions with finite outcomes. Treating the count unit as a **physical** unit mass remains an extra identification. Switching off an earlier donor while holding the initial report fixed can change subsequent answers. One must distinguish summing a subset of recorded increments from running a different experiment. The replay checks the full simultaneous releases separately, using both ends of every internal payment.

## Where the prediction first fails

Take all 4, 10, 20 and 35 allocations of one, two, three and four units respectively. The [follow-up](acquire_central.py) forks each from each of the 2,080 original starts per priority, 143,520 trials per priority. It checks identical signed continuations on reversing worker traversal. The [reader](central.py) verifies initial reports, each worker's balance along the way, internal payments at both ends, terminal reports and both exit counts. Use one count per distinct starting report. Replays and the two priorities are controls, not independent samples.

| Total n | Allocations with variance n/5 | Variance of the signed sum or difference on the others |
|---|---:|---:|
| 1 | 4 of 4 | |
| 2 | 10 of 10 | |
| 3 | 20 of 20 | |
| 4 | 33 of 35 | 821/1040 |

The coefficient and exceptions were calculated on the door reports before acquiring the central menu. The four distinct donors were also checked in all 24 orders by joining the measured single admissions on their next door reports. This is an inference about local quantities determined by the matched doors, with no assertion of identical preceding records. Previously measured single and paired admissions are repeated controls.

The two exceptions put two units at 21 and two at 3, or two at 38 and two at 10. On exactly 11 reports per exceptional allocation one leaf collects twice. Its two payments cancel in the signed count. The variance drops by $2(11)/2080$ below $4/5$.

**Why only these allocations?** In the inequality for two exits and four units, equality forces $r=0$, $d=2$ and exactly four issues at the intervening neighbour. Each of its two adjacent donors must send there once more than its own collector count. Neither donor can pay the collector twice. That would require three payments to the intervening neighbour and thus at least seven issues. At most four grants, one return from that neighbour and one from the donor across the centre are available. The latter donor has no collector payment left in the budget, so can use each door at most once. Both adjacent donors must therefore pay the collector once and the intervening neighbour twice. Each needs at least four issues and receives at most two. This forces two grants at each.

## A calibration-free comparison to reserve

Let one signed count represent an independently determined defect amplitude q in mass units, and let the independently weighed ordinary mass per central grant be $m_0>0$. On the distinct-donor domain the variance slope in those units would be $q^2/(5m_0)$. If observers also establish a separated dense family of physical cuts of spacing s and the same response on those cuts, the dictionary in [composed_deep_law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) would give $a_0=Gq^2/(5m_0s^2)$ on its linear extension. The finite measurements make no such extension to arbitrary mass.

There is a way to challenge this dictionary without first inferring those constants. Compare four distinct donors to one of the two exceptional allocations at independently matched ordinary mass. If the same root-variance rule applies in both and each corresponding cut has the measured response, the ratio of **excess** contributions per cut, exceptional over distinct, must be
$$
 \sqrt{(821/1040)/(4/5)}=\sqrt{821/832}.
$$
A rule responding to total admission alone gives one. For the same set of cuts, the same weak linear response to their effective mass, and identical calibrated geometry, the ratio survives summation in a motion or light prediction after subtracting the ordinary contribution. Changing the ordinary distribution, stresses or optical paths requires separate controls. This proposed contrast compares two simultaneously funded menus on the uniform ensemble. No such calibrated motion or light measurement was made here.

**Scope.** The variance is in exit-count units per admitted unit. It comes from the observers' actual transfers through a particular boundary geometry. Changing donor class changes the harmonic weights. The result supplies no mass per unit, physical radius, separated family of cuts, area response or link from these counted fluctuations to an excess measured in motion and light. Those are required for OW-19. The [earlier control](GRANTS.md) on unsigned receipts and a long cumulative count still applies.

Run **python3 -IBS central.py** here. To repeat the native acquisition and compare the stored bytes, run **python3 -IB acquire_central.py** in the reference environment.
