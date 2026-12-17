# Can a single receiver map a moving charge?

**P and W each recover nine locations, three independent directions and the same 43 possible one-pass routes from one signed field channel and a local stock calibration.** Neither receiver gets a list of which ports meet. Echoes alone admit eight placements. A binary exchange comparison selects one. Reading first-arrival times as distances fails on these same observations.

[Mirror readings](echo_atlas.json) · [Conditional map](echo_map.json) · [Exchange and motion](echo_trial.json) · [Path predictions](echo_path.json) · [Interruptions and clocks](echo_checks.json) · [Independent checks](echo_score.json) · [Finite identities](EchoAtlas.lean)

## 1 · What is supplied?

Use Reciprocal Seam v4 on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202. The run manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [station extract](compass_source.json) and [six-ring extract](phase_chart.json) fix the contacts. The experiments are simulated follow-ups on that registration. The preparation, 27 addressable switches, local port registration, field step, station roster, repeatability and stopping operations are apparatus. No archive entry reports the experimental outcomes. The apparatus uses the same nine names as the [previous colour experiment](RECONSTRUCTION.md#two-remote-field-receivers). This reanalysis was designed with that result known. The two decoders receive no earlier coordinates. The numerical forecasts are locked before the corresponding new checks.

P reads port 8 at 1549354416. W reads port 3 at 1549354392. Label A here means the survey at P, B the survey at W. They take over the two private name lists of the earlier experiment. The two receivers in that experiment are different holders. H and K here belong to this nine-station set. None of these letters implies a common apparatus with the gravity or guide runs.

## 2a · What does each home hear?

Start with a local stock on each of twelve ports and count its destinations after one all-open interval. The [stock reader](compass_map.py) removes the constant mode and finds the highest unresolved band in the remaining probabilities. Both receivers find rank three. On the three measured gateways this band fixes the Gram matrix in units of one material step. The entry budget of 0.00012 uses the calibrated 0.0000004 frequency tolerance and the observed gap. It includes no error for changing the material comparison rule.

Send both signs of a unit magnetic impulse at the home port. Read half their electric difference at the same port for seven writes. A remote mirror multiplies its own electric reading by a fixed unknown gain, waits zero or one extra local write and supplies a magnetic impulse through its own port. The switch sets either polarity or disables the mirror. Each survey has 1,459 settings covering an empty return, two signs per mirror and four signs per unordered pair. No remote amplitude or timestamp is returned.

Call the first one-way index and amplitude to port \(i\) by \(r_i,l_i\). Call its gain and extra wait \(g_i,w_i\) and the positive home gain \(h\). Write \(J\) for the reciprocal one-write response between the ports. The [reader](echo_map.py) uses three contrasts.

| Home contrast | Write | Leading contribution |
| --- | --- | --- |
| Half difference, one mirror | \(2r_i+w_i\) | \(hg_i l_i^2\) |
| Half sum less empty | \(2r_i+2w_i+1\) | \(e_i=hg_i^2 l_i^2 J_{ii}\) |
| Mean weighted by both signs | \(r_i+r_j+w_i+w_j+1\) | \(D_{ij}=2hg_i g_j l_i l_j J_{ij}\) |

The last entry can vanish. The two single returns determine every wait and flight index. Odd powers at both mirrors require a visit to each. Four visits take at least three intervening writes. The two exterior legs can save at most one write since all flights are one or two. Thus at the specified mixed write only the two orders of visiting both mirrors once contribute. Each mirror must keep its gain and wait across the trials.

For signed face incidences \(b_i\) and diagonal area weights \(A\), the one-write response is \(J_{ij}=b_i^\top A^{-1}b_j/3\). The ratio \(|D_{ij}|/(2\sqrt{e_i e_j})\) gives \(|J_{ij}|/\sqrt{J_{ii}J_{jj}}\). Conjugating the free potential recurrence by \(A^{1/2}\) gives reciprocity. The [separate replay](echo_score.py) uses integer impulse coefficients with denominator \(8640^n\) at write \(n\), convolving only at active ports. It checks all 20,426 signed bins through seven writes within 0.501 of one bin of width \(10^{-12}\). Every tap lies in the inner two rings. Leaving the sixth ring and returning costs at least ten dual moves. This calculation needs no reflecting outer wall.

The uncertainty calculation allows one bin per raw reading. The largest propagated ratio uncertainty is below \(1.1\times10^{-6}\). On this chart two signed rows with a common face have normalized magnitude at least \(1/32\). If they share both faces the rows are parallel. The least observed nonzero value is \(1/17\). A ratio threshold of 0.0001 separates the classes. Silencing a mirror removes its calibration. A spurious early mixed contribution fails the timing check.

## 2b · How do the echoes give positions?

Use the flat reciprocal comparison of [the stock and field survey](compass_map.py). Assume the participating stations are connected through enrolled contacts and each station meets three distinct faces. Each true contact shares a pair of faces, giving exactly two zeros in its three by three response block on this registration. The row and column without a zero identify the candidate crossing. The zeros pair the side ports. Crossing reverses the three matched axes. Extend along each candidate graph by adding the crossed step. Keep every connected subset on which positions and frames agree around closed walks.

Both homes find ten candidates and 26 consistent subsets. These give eight sets of step words relative to home. Choose the binary contact query that minimizes the larger number of remaining placements. Break ties using the faintest coupling to a side port. Both choose H0 against K10. These two ports have parallel face rows, so a magnetic comparison alone could misidentify them. A positive answer would leave seven maps. A negative answer leaves one map, with seven compatible subsets. The result identifies locations without deciding every possible graph.

Book the registered full exchange of a positive single with a vacancy through one candidate port. At the queried port on the other station, multiply the immediate electric change by a signed pulse before the first field advance. Reverse the pulse on a second copy. Divide the home difference by the same difference with a forced unit report. Direct electric backgrounds cancel. A common seam gives one and two different seams give zero. The forced and muted comparisons are essential to interpreting a missing return.

| Comparison | P | W |
| --- | ---: | ---: |
| H0 with K10, both directions | 0 | 0 |
| Smallest forced half difference on that query | 0.00636574 | 0.05092592 |
| T10 with X8, both directions | 1 | 1 |
| Separations of stationary and directed bins at write three | 944 bins | 314 bins |

The surviving words have rank three. Applying the local Gram fixes the nine positions up to a rigid transformation, including a possible reflection. The largest difference of squared ranges from the earlier colour experiment is below \(5\times10^{-6}\). The geometric assumptions include reciprocal transport, the step unit, the signed permutation rule and flatness. A different family of transition rules would require a new identifiability test.

## 2a and 2b · Where did the colour go and when?

Use the tree through X on fresh launches and turn all mirrors off. Hold the charge at an interruption. On the same port measure the electric increment from the moment of handoff through the third field write, and subtract that increment on a copy parked at launch. Both home seams also carry direct electric changes. Taking the increment removes those static contributions. Including the direct change instead shifts the calibrated bins on the far side of the home seam by 1,375,000 units. The numerical labels must then change, but the minimum separation of the 73 bins remains 944 at P and 314 at W. The tree fixes the terminal electric change by its endpoints. Linearity of the ensuing field evolution makes the observed bin the difference of two calibrated terminal signals up to rounding. Neither receiver reads a colour label.

At resolution \(10^{-6}\), P resolves 13, 37 and 73 groups at successive writes. W resolves 29, 69 and 73. The last reading at either home distinguishes all 72 oriented transfers and zero against a three-bin matching radius. Zero alone leaves the nine possible stays indistinguishable. The [path reader](echo_path.py) recovers the conditional stays by column normalization with a uniform launch mixture. One visit per edge of a tree fixes a unique path for every allowed endpoint pair. No individual history is asserted for an unknown stay.

The unlabelled graph admits two matchings. The directed support leaves one. A rigid transformation on the home star aligns all nine locations within \(4.42\times10^{-7}\) steps. The same field channel reads the zero return for the [active splitters and idle phase experiments](phase_order.md). A muted passive price removes the timing marker. Both surveys recover the three dispatches with respectively five, five and six groups. At \(2^{52}\) simulated trials per frequency setting, all 288 interrupted histograms agree in support. The largest discrepancy from a predicted frequency is \(2.36\times10^{-8}\) or less. The largest discrepancy in a predicted centroid is \(4.05\times10^{-8}\) steps or less.

A common active modular interval lies in [133.0136, 133.4732] and the resting interval in [132.4418, 134.1133]. The inferred conversion admits unity. Assigning the common interval to each group gives velocity differences below \(2.5\times10^{-9}\) steps per modular unit after alignment. This is the residual between the two estimates. The clock and Gram intervals set the wider physical uncertainty. The group assignment has not been proved for propagation between field writes. The observed charge releases, magnetic pulses and calibrated stocks are separate comparisons at the same home.

## Can one route itself require three dimensions?

![Both surveys place T more than half a step from the plane through P, V and X. The control route fits in a plane.](echo_height.svg)

On one stopped release P and W read their two commuting terminal electric bins jointly. Both are functions of the stopped electric changes. Each home decodes its own bin and the launch label. After matching their private names by directed support, the two homes agree on all 17 joint bins from the two launches. Swapping two records at one receiver breaks agreement.

| Launch | P bin | W bin | Recorded frequency | Positions through five groups |
| --- | ---: | ---: | ---: | --- |
| P | −1,159,862 | −1,219,079 | 0.062499066 | P, P, V, X, T, T |
| V | 1,670,889 | 606,745 | 0.124997204 | V, V, P, W, Z, Z |

The bin width is \(10^{-6}\). The two reported numbers select an endpoint at each home. The one-pass tree and the independently recovered visit order imply the intermediate positions. Separate interrupted copies test the predicted distributions. No observer monitors every intermediate vertex on the unbroken release.

Consider the first route without its waits. Its three displacements go from P to V, V to X and X to T. Could all four visits fit in a plane? On fresh copies each receiver reads the six squared colour distances between the four sites. For each pair, use the zero bin at that same home port for recombination at twelve angles. The reader measures the squared length from the second derivative of the colour fringe, using the active calibration. This step uses the colour distance law and the booked exchange apparatus. It uses no stock axes, fitted positions or agreement on a positive spatial orientation.

Write \(D_{ij}\) for the squared range between positions \(i,j\) in the sequence. For \(i,j=0,1,2\) the ordinary inner product of the two successive steps is

\[
 G_{ij}=\tfrac12(D_{i+1,j}+D_{i,j+1}-D_{i+1,j+1}-D_{ij}).
\]

The two smallest eigenvalue estimates are 0.10557247 and 0.10557313. With \(1.2\times10^{-7}\) frequency tolerance, the twelve weights of absolute sum 54 give a squared-range error bound of \(\delta=54\cdot4\cdot1.2\times10^{-7}/0.49\). Each entry of \(G\) has error at most \(2\delta\) and its operator norm error is below 0.000318. Every compatible Gram matrix has rank three. Three dimensions suffice by factoring this Gram and summing the three displacements. A plane is excluded even if the two surveys disagree on handedness.

A second certificate avoids the numerical eigensolver. After adding the full entry allowance \(2\delta\) in the less favourable direction, every diagonal exceeds 0.9998 and every off-diagonal magnitude is below 0.4474 at both receivers. [The finite inequality](EchoAtlas.lean) gives \(u^\top G u\ge0.105\lVert u\rVert^2\) for every real triple. The [interval test](test_echo_atlas.py) checks those six hypotheses for each instrument.

For the second route V, P, W, Z, the least eigenvalue intervals both contain zero. The independent echo map realizes the route in a plane. Both histories have three moves. The rank test is sensitive to their geometry. Across both routes the eleven distinct squared ranges per home differ from the echo maps by at most \(1.59\times10^{-6}\).

**A length the receivers can compare.** How far from the plane of the first three sites is the fourth? If \(a,b,c\) are the successive displacements, the squared height is the minimum of \(\lVert x a+y b+c\rVert^2\) over real \(x,y\). For fixed \(x,y\) this is linear in the six squared ranges. Its minimum over \(x,y\) is therefore concave as a function of those ranges.

The [height calculation](echo_height.py) uses rational arithmetic and rounds each squared-range allowance up to 0.000053. At all 64 corners of this box the two by two base Gram is positive definite, hence it is positive definite throughout. Minimizing at every corner gives a lower bound throughout by concavity. For the upper bound fix the minimizer at the measured centre and maximize that one linear function over the corners. Intersect with nonnegative squared heights. Both receivers put T **between 0.5252 and 0.5263 steps** above or below the plane through P, V and X. For Z relative to V, P and W both allow zero and put the height below 0.0179. The figure joins measured sites in order. It assigns no continuous motion between them.

[Joint field bins and range counts](echo_steps.json) · [Range and event reader](echo_route.py) · [Rank estimates and residuals](echo_route.json)

## Can a clock recalibration make first arrivals into ranges?

Each home measures only one or two writes to any of the 27 mirror ports after removing its wait. Even allowing any port choice at each end, the pairs of readings have at most four values. Suppose each home applies an arbitrary conversion and each target adds an arbitrary delay common to both resulting ranges. Subtraction removes that delay. Five separated range differences refute the hypothesis.

| Target | P range less W range, including stock uncertainty |
| --- | ---: |
| H | [−0.90460, −0.90389] |
| V | [−0.70151, −0.70110] |
| X | [−0.27255, −0.27171] |
| T | [0.27171, 0.27255] |
| Y | [0.70110, 0.70151] |

Two targets must share one pair of times. Their true differences are separated by over 0.202 steps, so one of the four individual ranges must miss by over 0.0505 steps. The proof in [EchoAtlas.lean](EchoAtlas.lean) allows arbitrary conversion functions. This leaves waveform information, other propagation experiments and settings with direction-dependent delays open. The earlier displacement experiment supplies an independent position test through a different coupling. The timing obstruction applies to these earliest field responses only.

[Replay instructions](RECONSTRUCTION.md#provenance-and-replay) · [Controls and replay tests](test_echo_atlas.py)
