# Which clock comparisons survive a change of observer?

**2a · Observer measurements.** A common turn per active write
[predicts the signs](CLOCK_FIT.md). Substituting the fourth root of
the number of intervening records loses at least **181.81 nats**
on 4,088 level 2 signs, even allowing a free scale in the range below.

**2b · Agreement.** On all [eight Loom settlements](manifest.json)
receivers 0 and 79 or 319 can identify the same paired contacts.
Two events predict every later contact count on that pair. The
resulting clock offsets generally fail to close around a loop.
A test combining hand signs with returns of journal ancestry places
a bound on a proposed relative rate. It leaves the physical light
return and moving clock comparisons open.

[Calculation](relativistic_clock.py) · [Results and event examples](relativistic_clock.json)
· [Tests](test_relativistic_clock.py). This is a retrospective analysis
of Unison Loom, a candidate. The final law is open.

## Two events predict a third

Use the [screen paper](../../../paper/screen_microphysics_and_observer_synchronization.tex#L1738),
**prop:clocks**, and the [Lean cross multiplication test](../../../Lean/Time/ClockComparison.lean#L169).
A shared event here is a comparison identified at both endpoints by
partner and occurrence, with the two exchanged load records verified.
Let \(s_i,s_j\) be its appointment slots, numbered 1 to 3. The contact
counts are \(3(k-1)+s_i\) and \(3(k-1)+s_j\) on occurrence \(k\).
The first two events fix slope one and offset \(s_j-s_i\).
The held equality is guaranteed by reusing the same slots.

| Full active histories | Pairs over runs | Later comparisons | Mismatches | Corner loops with nonzero offset |
|---|---:|---:|---:|---:|
| Level 1 | 480 | 6,000 | 0 | 129 of 168 |
| Level 2 | 1,920 | 169,920 | 0 | 490 of 648 |

For example, L2-6093 gives offsets 0, −2, −1, 0, 2 around
0, 16, 32, 48, 64 and back to 0. The sum is −1. A family of
positive affine conversions to one common timestamp for each
comparison would have equal slopes along each edge. Its offsets
would telescope. This cycle rules out that identification of the
**appointment numbers**. Grouping all three appointments into one
local write loses the offsets. Neither calculation measures a boost.

For a control use the [intensity counters](TICK.md) on distinct
hexagons, the least numbered incident hexagon at each home. At a shared
contact take the count through the previous active write. Use the
first contact, then the first with both counts strictly greater, then
repeat that rule once. On level 2 this gives a triple on 863 of 880
eligible pairs. The third event rejects the exact affine relation on
733. The corresponding level 1 counts are 158 of 240 and 117.
Homes 0 and 16 on L2-6093 report (0,0), (1,3), (2,4) on writes 1, 10,
11. Noisy integer counts need not track a steady ratio exactly. The
triples share reports and supply no independent trials of time dilation.

## Two returns bracketing one phase interval

Take a weaker question than fitting a whole sky. Suppose only that
outward and inward **commitment** lags to home 0 act like direct radial
light times with zero turnaround. Also suppose that the homes stay at
rest, a common oscillator frequency measures proper time, and active
writes span the same central time across homes. Test a consequence of
[the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1834),
**prop:cap-echo**. For a return of \(2d\) central writes of duration
\(\Delta\), eliminating areal radius predicts the rate ratio

\[
 q_d=\operatorname{sech}(dc\Delta/R)=\frac{2x^d}{1+x^{2d}},
 \qquad x=e^{-c\Delta/R}.
\]

Allow all \(0\le x\le1\), including limiting values.
The central turn \(\theta\) is free between 0 and \(2\pi\) radians
per write, a choice of winding branch. The predicted sign phase
at origin \(i\) after \(a\) writes is \(a\theta q_{d_i}\).

For each sign take the previous reset at the **origin** and the
trigger at that same home at the end of the interval. If their local
writes are \(u,v\), require the two triples of active commitments

\[
 (0,u-d)\to(i,u)\to(0,u+d),\qquad
 (0,v-d)\to(i,v)\to(0,v+d).
\]

The [ancestry test](JOURNAL_RANGE.md) and rebuilt active hashes give
these lags by induction. Keep \(u-d\ge1\) and \(v+d\) through the
actual stop. As in the earlier sign forecast, \(v\le24\) for numerical
stability. The return can arrive later. For example, the relay at
119 in L2-6093 has triples (2,11,20) and (3,12,21) and a plus sign after
one write. This hand stays there. In general it can cross after
accumulating the phase, with its sign then measured at another home.
The detector model includes that transport. At 0 itself the lag is
zero and both paths reduce to the local events.

| Level 2 subset | Signs | Origins | 95% lower bound on \(q_{13}\) | Gain bound against \(q_{13}=1/2\) |
|---|---:|---:|---:|---:|
| All matched intervals | 1,066 | 245 | 0.5768 | ≥6.16 nats |
| Omit longest settlement 6093 | 759 | 214 | 0.4903 | ≥2.81 nats |
| No crossing | 17 | 16 | 0 | ≥0.27 nats |

Thirteen is the one-way lag to relay 319 in the journal comparison.
The bound at that lag uses all the listed origins and the functional
form above. It is no separate calibration of home 319. The two
sensitivity checks lose the half-rate exclusion at this threshold.
A constant rate remains allowed. The [four-station obstruction](RANGE_GEOMETRY.md)
independently rules out interpreting **all** direct ancestry lags as
optical distances. No field pulse or reply was added here.

### How the limits are obtained

Use the [conditional sign probabilities and cell bounds](CLOCK_FIT.md).
Let \(Q\) be the sign law from the uniform per-write rate **fitted only
on level 1**, 0.52534 radians. Given the design, including transfers and
stop, each proposed level 2 sign law \(L\) obeys
\(E_L[Q/L]\le1\). Keep \(\log L\ge\log Q-\log 20\) for at least 95%
coverage under the model. This permits fitting the nuisance central
turn. The coverage applies separately to each specified comparison.

For each lag sum the log scores on 7,200 angular cells. Bound the
score over each cell by its tangent and quadratic remainder as in the
calibration. In any rectangle of \((\theta,x)\), both nonnegative,
the smallest and largest possible turns at each lag occur at opposite
corners by monotonicity. Sum the separate maxima over intersecting
cells. Discard a rectangle only when this upper bound falls below the
cutoff, allowing \(10^{-8}\) nats for numerical error. Bisect both
coordinates through depth 12, visiting boxes in order of their lower
\(x\). The first surviving leaf gives a conservative lower bound.
For the half-rate control fix \(x\) and maximize the bound over
7,200 central intervals. These are floating point calculations.

## Does counting an interval give the same clock?

The spacetime paper's [count clock](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L611),
**thm:source-count-clock**, requires a population approximating
timelike diamonds with common event weight and four-volume convergence.
Loom supplies the finite ancestry order. Use only intervals starting
at an active reset, regardless of whether a return fits. At the same
home \(i\) after \(a\) writes the closed interval has size

\[
 N_i(a)=\sum_j\max(0,a+1-2d(i,j)).
\]

Indeed a record at \(j\) must be at least \(d(i,j)\) steps from
either tip. Thus \(N_i(1)=2\) and \(N_i(2)=6\). The ratio of
fourth roots is \(3^{1/4}\), so the raw rule already misses exact
additivity along an assumed stationary line.

Replace the phase of each such interval by
\(\alpha(N_i(a)/2)^{1/D}\) with any \(0\le\alpha\le2\pi\).
Use the same continuous cell bound, including the final half-cell
since the exposures can be nonintegral. On 4,088 signs the frozen
per-write law gains at least 181.81 nats over \(D=4\) and 119.78
over the surface comparison \(D=3\). Omitting 6093 gives at least
132.32 and 99.06 nats. This excludes the uncorrected finite conversions
on these spans. No convergence claim for finer populations follows.

## Which relativistic checks remain?

The [shared evaluation](../../evaluation/README.md) lists no Loom
scorecard. The [Cadence](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/cadence/SCORECARD.md) and
[Phase Ledger](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/phase_ledger/SCORECARD.md) scorecards name the
following requirements. Their grades belong to their own laws.

| Question | Evidence on Loom and missing comparison |
|---|---|
| H-BALL and W-ORDER | The commitment order gives matching active prefixes and relay ancestry on the two receipts. The appointment clock passes the pairwise third-event check. This establishes no unique physical synchronization. |
| G1, proper geometry and frames | A calibrated phase per write and a radial rate bound under stated inputs. Independent physical echoes, a proper ruler and moving frame comparisons remain open. The alternative **thm:three-surveys** needs three moving surveys with measured round rulers at common depths. |
| OW-21, Lorentz comparisons | No transported hand here keeps ticking after its crossing write. The records give no moving standard for testing dilation against measured speed, contraction, transformed electric response or a common limiting cone. Rotations and pair agreement alone do not supply the boosts of **thm:operational-cone-selection**. |
| OW-27, local metric | A matched light signal with calibrated delay or rate and a bent bearing around the same weighed source remains open. See **prop:clock-echo-bearing** and [the source control](GRAVITY_DIRECT.md). |

The [single-crossing comparison](CARRIAGE.md) bounds a terminal
phase reduction and exhibits ten recorded crossings that exclude
one identification of physical motion on the field chart.

A deciding comparison would use the same two identifiable source
returns on a resting clock and a separately calibrated clock carried
across several writes. Hold out a third matched event and a reversed
journey, compare both rates to independent ranges, and check actual
turnaround delays. An assignment of a different frequency at each
home can absorb a proposed lapse in all the hand phases.

~~~sh
python -B -m model.candidate_laws.unison_loom.relativistic_clock
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_relativistic_clock.py
~~~
