# Can an observer follow a charge without its address?

**2a · Yes, with an initial list of possible homes.** In four
settled Unison Loom histories with 320 homes each, observers
0 and 319 can pick out a single moving vacancy or double.
Hide which member of a group carries the opposite charge.
Using hand detector firings and the preceding closing
electric readings, the true home ranks first at **199 of
213** openings. The eight gradient modes of the
[Maxwell reader](MAXWELL.md) give 191. Firings alone
give 93. All three readers know the initial inventory.

Predicting the **next** home is harder. The full electric
reader ranks the next home or disappearance first 48 times.
Revealing every current load gives 51. A second electric
meter, withheld throughout, resolves opposite responses.
[What energy does this measure?](TRACK_WORK.md)

[Track calculation](electric_track.py) · [Enumeration and checks](test_electric_track.py)
· [Electric instrument](BALANCE.md) · [Deliveries](manifest.json)

## 1 · What persists?

Use the eight existing random settlements. The receivers
are 0 and 79 on L1 or 0 and 319 on L2. They check the active
receipts and compare the two ends of each contact after
delivery. The manifest with LF endings has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The records have been explored. Predictions here withhold
specified columns and later reports in a retrospective replay.

Subtract one from the load. A vacancy has sign −1 and a
double has sign +1. A contact of either with a single
holds or exchanges them with equal probability. Two like
discrepancies stay. Unlike ones disappear together. The
excess is invariant. Start at the first active opening with
just **one** of the less common sign \(\sigma\). From then
to its encounter with the other sign, that discrepancy
cannot branch or be replaced. Losing it ends active repair
at the close of that write. This gives a way to define
identity without assigning serial numbers to equal objects.

| Settlement | First opening | Sign | Possible homes then | Openings followed | Distinct homes visited |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 38 | + | 4 | 128 | 83 |
| L2-7093 | 49 | − | 4 | 39 | 28 |
| L2-8093 | 40 | − | 10 | 27 | 23 |
| L2-9093 | 26 | + | 11 | 19 | 12 |

Three L1 histories supply 26 openings in total. L1-7092
goes directly from two of the minority to none. Keep that
settlement as ineligible. No lifespan beyond settlement
can be inferred.

## 2a · What the reader gets

Use the wiring, appointment order, loads at initialization
and the sign of their total excess. At the selected opening
supply the **unordered set of all nonsingle homes** and the
fact that one has the minority sign. No member is tagged.
Give every candidate the same initial weight. These are
analysis weights. The preparation does not imply a uniform
conditional law at this later opening.

For that first estimate use the preceding closing readings.
Thereafter the reader gets just the next closing readings,
the homes with a hand measurement during the completed
write and the fact that another active opening occurred.
Withhold both endpoints' transaction words, subsequent
inventories, opening comparisons, loop reports, sign values,
future duration and the seed. The test harness checks the
records and uses the hidden answers for scoring. The
`track` generator receives only the declared inputs.

For example, L2-6093 starts this test at homes 139, 169,
272 and 284. The full reader favours 169 with weight 0.485.
That is where the double is. It gives only 0.061 to the
next answer, 174. At opening 39, even with the new firings,
it favours 284 and misses. At 40 it puts 172 first. The
double is still at 172 at 41. The numbers are normalized
weights on histories compatible with the disclosed records.

## Which alternatives survive?

Represent a possible reading by the set of occupied homes
and the location of the minority. Here occupied means
nonsingle. Integrate the fresh fair offers over the three
appointments at each home, respecting their shared order.
For each continuing branch mark both ends of a move.
The hand fires exactly where at least one move occurred.
Discard a branch if it fired elsewhere or missed a required
firing by the last visit. Drop annihilation branches only
once a new active opening is given. Add the weights of
indistinguishable alternatives. No sample of the possible
paths is needed.

Let D sum the three signed electric readings at a home.
Let \(L=DD^T\), \(G=L^+\) on the space of zero total charge.
For each surviving branch the predicted charge q is its
current load minus the load at initialization. The outward
sums y of the closing meter have conditional mean q and
covariance \(L/s\) at \(s=1/3\), by [Gauss balance](BALANCE.md).
Multiply each weight by
\[
  \exp\{-s(y-q)^T G (y-q)/2\}
\]
and normalize. The trigger mask depends on the opening
differences. The closing errors are independent of those
differences and have no feedback into repair.

For the reversed comparison substitute \(-q\). For the
angular comparisons use \(V V^T\) in place of G, where V
contains the three dipole columns or all eight gradient
columns of [the Maxwell instrument](maxwell_sky.py).
Indeed \(V^T y\) is exactly the measured gradient vector
and \(V^T L V=I\). The complementary reader uses \(G-VV^T\)
with all eight removed. No circulation modes enter. The
Maxwell projection alone supplies neither the detector
firings nor the initial list.

## Forecast before the next offer

For each weighted alternative, sum the probabilities of
all possible appointments in the upcoming write. Keep an
extra outcome for loss. The loop field does not bias the
offers because the difference cancels the shared mean.
No later admission or firing is used for this forecast.

The [algorithm](electric_track.py) keeps only the necessary
occupancy bits. First follow all possible paths of the
minority forward. Then go backwards. After the last contact
the location or loss alone suffices. If the current pair
contains the possible location, retain both inputs and
everything needed after either move. Otherwise retain
both inputs if either output is needed later. Omitted
inputs cannot affect the forecast, by induction. Disjoint
contacts commute. The [small test](test_electric_track.py)
checks both orders of a nine-contact example by enumerating
all 512 offer words for each preparation, with and without
conditioning on the whole firing pattern.

| L2 reader | Current first | Next first | Next in top five | Next log score | Loss to full information |
|---|---:|---:|---:|---:|---:|
| Firings | 93 | 35 | 109 | −559.93 | 128.52 |
| Reversed electric | 115 | 34 | 90 | −2896.04 | 2459.41 |
| Dipole | 175 | 44 | 129 | −510.51 | 79.02 |
| Maxwell gradients | 191 | 46 | 136 | −481.32 | 51.18 |
| Remaining gradients | 196 | 49 | 141 | −466.21 | 37.14 |
| All gradients | 199 | 48 | 143 | −460.29 | 31.25 |
| Current loads revealed | given | 51 | 151 | −428.67 | 0 |

All 213 openings contribute, including four terminal
forecasts. Rank a tie last within its group at tolerance
\(10^{-13}\). Firings alone leave just one possible
address 92 times. The final column sums the relative
entropy in nats from the next outcome law with current
loads known to each forecast, at the actual prefixes.
The log score sums the log probabilities of actual outcomes.
The two comparisons use overlapping histories. No count
of independent trials is implied.

With all current loads known the largest probability in
each next-outcome law bounds any reader's conditional hit
probability before the fresh offers. The sum of those maxima
on the recorded L2 prefixes is 59.23. This is a sum of
conditional bounds along these paths. A realized count can exceed it. Positions at the next opening
are genuinely uncertain under the stated offer law.

Without 6093 the full electric reader still ranks the
current home first 72 times in 85, compared with three
for firings alone. The eight-mode reader gives 63. On L1
the full reader gives 22 in 26 and firings alone 13. Both
rank the next outcome first six times.

## Does a different meter see this charge?

Freeze the two estimated occupancy columns A at every
opening, one for the minority and one for the remaining
discrepancies. Only now use the true occupancy columns X
and the withheld outward opening sums y. The latter use
the average of both readings on each seam. Test
\[
  \mathbb E[\sigma y_t]=b+X_t\beta
\]
with a separate arbitrary static background b in each
settlement. The stated unit response predicts
\(\beta=(1,-1)^T\). Equal gains would mean no charge
distinction at this resolution. This test permits a
different gain from the one used to locate the source.

Centre A and X in time separately in each settlement,
giving \(\tilde A,\tilde X\). With M the tested metric
(G or its indicated part) sum over the active openings,
\[
 r=\sum_t\tilde A_t^T M\,\sigma y_t,\qquad
 H=\sum_t\tilde A_t^T M\tilde X_t,\qquad
 \Sigma=\sum_t\tilde A_t^T M\tilde A_t/s .
\]
Under [the declared instrument](law.py), condition on
all load and contrast records and all closings. The
opening averages retain independent Gaussian errors
with variance \(1/s\) per seam. The two opening errors
have the same variance and their difference is independent
of their mean. Since \(MLM=M\), r has mean \(H\beta\)
and covariance \(\Sigma\). Report \(H^{-1}r\) with
covariance \(H^{-1}\Sigma H^{-T}\). If H loses rank the
reader returns no estimate. [Lean](ElectricTrack.lean)
checks the determinant identity.

| Gradient readings | Minority ± SE | Others ± SE | Difference ± SE |
|---|---:|---:|---:|
| L2, all | 0.919 ± 0.143 | −0.988 ± 0.069 | 1.907 ± 0.160 |
| L2, all without 6093 | 1.249 ± 0.265 | −0.962 ± 0.098 | 2.212 ± 0.291 |
| L2, Maxwell | 0.694 ± 0.269 | −0.941 ± 0.139 | 1.635 ± 0.301 |
| L2, Maxwell without 6093 | 2.576 ± 0.658 | −1.029 ± 0.240 | 3.605 ± 0.751 |
| L2, remaining gradients | 1.003 ± 0.170 | −1.004 ± 0.080 | 2.007 ± 0.191 |
| L1, all | 0.028 ± 0.541 | −0.923 ± 0.319 | 0.951 ± 0.649 |

These are separate model standard errors. The angular
estimate without 6093 overshoots one by 2.39 standard
errors. Keep that tension alongside the [quadrupole
discrepancy](MAXWELL.md#step-1--predict-a-second-instrument).
The small spheres alone do not resolve the minority gain.
The readers share histories and no allowance covers the
exploration of these data.

## 2b · What the receivers agree on

The receiving homes can compare the same addresses, local
versions, arrivals, charge estimates and losses after
delivery. The charge is a relative central electric response
in the [Loom action](ACTION.md). The signs assigned here
are vacancy and double, and a single is the baseline.
The distinct upper and lower singles in the
[particle paper](../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex)
belong to a labelled construction. No such distinction has
been measured in this track. A whole discrepancy transported
by the repair and a description in terms of just its recorded
occupancy changes give the same reports.

The angular signals admit the conditional Maxwell reading.
Neither a physical three-dimensional trajectory nor a proper
duration follows from these addresses. The minority always
disappears on the selected histories. Spin, exchange
statistics, persistence under independent preparation and
electron identity remain open. Loom is a candidate. The
final law remains open.

~~~sh
python -B -m model.candidate_laws.unison_loom.electric_track
python -B -m pytest -q model/candidate_laws/unison_loom/test_electric_track.py
~~~
