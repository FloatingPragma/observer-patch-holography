# When can the receivers first read the message?

**At a 1% error limit the far group needs 9 to 22 more
reports than the near group across 38 settled L2 Unison
Spindle histories.** The groups read loop meters, electric
meters or both. In each of the 456 decisions we find a
rule that meets the limit and show that every rule with
the same inputs fails it one report earlier under the
calibrated Gaussian model.

This times access to information. The bits and meter values
are shared records. The forecasts, guarantees on error and
confidence bounds are calculations on the law. The duration
on independent clocks and the distance travelled remain
separate questions.
The final law has not been found.

**[Does the whole signal shift too?](WAVEFORM.md)** The
decision intervals give a far over near ratio of 0.97535.
A common additional shift of the responses gives a ratio
within 0.9947–1.0081 for the joint meter when measured as
a fraction of the interval at the source. With separate
mixtures of delays and unknown gains the mean changes
separate narrowly on these 38 histories. The
[repeat on 34 histories](WAVEFORM.md#can-the-receivers-test-the-mean-with-every-gain-free)
leaves the difference open.
On [one contact](WAVEFORM.md#can-the-four-readings-together-explain-every-change)
the four measurements together exclude a drop as large
as the observed eight reports even with free gain.

[Design](DESIGN.md) · [Disclosures](experiment.py)
· [Error bounds](channel.py) · [Results](timing.json)
· [Clock comparison](clocks.json) · [Tests](test_signal_time.py)

## 2a · What homes 0 and 319 can check

After settlement each receives the entire active record.
Count the matching copies once. Follow the
[two choices on one contact](../registration/PREFIX.md).
Each send changes a transfer and compensates it on the next
visit. Require the selected contact, reports, erased ledger
and stop to survive all four choices in both legal orders.
The observer knows the two launch addresses, the layout,
first opening differences and the ledger with **both**
choices removed. The controls include later records.
This is a question about a prefix of measurements available
in a late inbox. It gives no claim of live detection at launch.

Use the next 48 reports after each send. A report names
a label at the origin of each measurement. Combining such
labels makes a reproducible question on shared records.
It assigns no common elapsed time to the origins.
Use the same [near and far bands](DESIGN.md#which-records-reach-the-reader)
for both sends. The electric receiver gets the opening
average and closing of each selected contact. The loop
receiver gets four components at each selected corner.
The joint receiver gets both. No hand sign enters.

Apply the fixed rule at `8c938e01f` to the 72 field
histories. Sixty have no pair and four have too few later
reports. Of 48 separate preparations, 43 have no pair and
two have too few later reports. All three new eligible
histories and the eight earlier ones enter. The selection
describes a small subset of preparations. The matched Loom
control gives exactly the same fields on paired starts.
The hand signs change between laws.

## 1 · What is the earliest possible decision?

For each of 00, 01, 10 and 11, restore the two transfers
and their compensations. The [Collider calculation](../spectroscopy/drive.mjs)
takes only the disclosed controls and each trial ledger.
It predicts the meter means. Use the independent Gaussian
calibration, conditioning on the opening differences.
The opening mean is independent of its difference. The
stopping word depends on the differences and transfers.
Each retained meter component has error variance three.
The calculation assumes this distribution and the field
rule. A fixed seed supplies one reproducible measurement.

Divide every column by \(\sqrt3\). For a prefix write
\(m_i\) for the resulting means under word \(i\), \(Y\)
for the readings and \(D_{ij}=\|m_i-m_j\|^2\). The task
is to decide one bit. A reader must return an answer with
error at most \(\epsilon\) for **each** word. Test the two
bits separately, using only the respective window even
where the windows overlap.

**A necessary prefix.** For any pair with opposite tested
bits, ask the easier question with just those two words at
equal odds. The best binary test chooses the nearer mean.
Projecting onto their difference gives error
\(\Phi(-\sqrt{D_{ij}}/2)\), where \(\Phi\) is the standard
normal distribution function. The worst error over all four
words is at least this large. Maximize over opposing pairs.
Failures at one prefix exclude every shorter prefix since
the earlier data are contained in it.

**Two sufficient rules.** For a nearest-word decision an
error requires some opposing word to beat the true one.
Sum the two binary tails for each true word and take the
maximum. Count coincident opponents once and allow unit
risk for coincident opposite classes. For the other rule
take any unit direction \(v\). Subtract the largest
projection of a zero-bit mean from the smallest projection
of a one-bit mean. A threshold halfway between them has
worst error \(\Phi(-\mathrm{gap}/2)\).

Search for a direction between the two line segments
joining the means within each class. The squared distance
between points on those segments is quadratic in the two
interpolation coefficients. Try the stationary point and
the minima on the four sides of the unit square. Check the
actual gap of every direction, even for parallel segments.
Only the achieved gap enters the proof. The code uses
\(-D/2\) as a Gram matrix on zero-sum contrasts, since
the terms involving individual squared lengths cancel.
For weights \(w\) summing to zero the measured projection
in these coordinates is \(-\sum_i w_i\|Y-m_i\|^2/2\).
This represents the same change of origin for all four means.

Pick the smaller sufficient risk before opening the answers.
Stop at the first qualifying prefix. The rule depends on
the disclosed settings alone. The code pads both risk
comparisons by \(10^{-8}\) against claiming a sharp answer.
There is no selection on meter noise. The guarantee is per
decision. The sends, instruments and risk choices reuse data.

### What changes with an unknown meter zero?

Allow a different unknown constant in every column over
the tested prefix. Subtract the column means over that
prefix from all forecasts and observations. Orthogonal
contrasts still have independent unit noise. For the lower
bound choose two nuisance offsets that make the discarded
averages identical. Every decoder must work on this pair.
For the upper bound ignore those averages. The code computes
the centred squares by adding the successive mean changes
weighted by \(j(j-1)\) at report \(j\). There is no use of
a later measurement to centre a shorter prefix.

## 2a · The measured bits

Each range below covers both sends in the indicated sample.
A gap subtracts near from far **on the same send**.
The error column counts wrong answers at the first
sufficient prefix with the supplied meter zero.

| Histories | Risk | Meter | Near | Far | Gap | Errors |
|---|---:|---|---:|---:|---:|---:|
| 8 | 1% | Loops | 19–23 | 35–40 | 13–17 | 0/32 |
| 8 | 1% | Electric | 21–27 | 37–43 | 12–19 | 0/32 |
| 8 | 1% | Both | 18–23 | 34–39 | 14–18 | 1/32 |
| 3 | 1% | Loops | 16–23 | 34–37 | 13–18 | 0/12 |
| 3 | 1% | Electric | 17–27 | 38–40 | 12–21 | 0/12 |
| 3 | 1% | Both | 15–22 | 34–37 | 13–19 | 0/12 |
| 8 | 10% | Loops | 16–21 | 32–37 | 13–19 | 4/32 |
| 8 | 10% | Electric | 18–23 | 35–40 | 14–18 | 2/32 |
| 8 | 10% | Both | 15–20 | 31–36 | 13–19 | 2/32 |
| 3 | 10% | Loops | 13–19 | 31–35 | 14–20 | 2/12 |
| 3 | 10% | Electric | 14–23 | 34–37 | 13–20 | 0/12 |
| 3 | 10% | Both | 12–18 | 31–34 | 15–21 | 1/12 |

On L2-535093 homes 126 and 127 send 10 at contact 457
on labels 28 and 84. The near joint decision after 19
reports gives zero for the first bit. With unknown offsets
the first sufficient prefix is 20 and gives one. All 132
full-window decisions with known zeros are correct.
The 1% gaps with unknown zeros run from 12 to 19 reports.
The sharp prefixes survive both choices of risk and both
calibrations. This states when a decision of the specified
quality is possible. It does not ensure every answer is right.

For each actual word compare the full-window squared loss
to the chi-square law with one degree of freedom per scalar.
The smallest two-sided tails are 0.0223 among 96 tests
and 0.00240 among 36. Neither crosses its family cutoff
of 0.01 divided by the number of tests.

The [independent Taylor calculation](experiment.py) agrees
within \(1.5\,10^{-11}\) per meter component through report
24 from initialization. The late discrepancy reaches 1.904
in a loop component and 0.513 on the electric side. Repeating
the known-zero calculation with this other arithmetic leaves
all decision prefixes and answers unchanged here. A direct
check in the original meter coordinates, centring each
prefix afresh and solving the segment problem by least
squares, reproduces all 792 comparisons. The smallest
risk margins on the failing and passing sides exceed
\(8.7\,10^{-6}\) and \(1.4\,10^{-4}\), respectively.

In [the receipt](timing.json) each entry under a meter
is one send. For each arithmetic and calibration the triples
give the necessary prefix, sufficient prefix and answer,
first at 1% and then at 10%. The last answer and two-sided
tail use the known-zero calibration at 48 reports.

## Can changing the error target reverse the measured shift?

**Yes, even with exact earliest prefixes and correct answers.**
On L2-544093, homes 206 and 207 send 11 on contact 449
at reports 36 and 86. Keep the same joint meter with the
same zero. Use the nearest word. Each pair of lags below
starts at its own launch. Each interval runs from the first
decision mark to the second in one group.

| Admitted error per word | Near lags | Far lags | Near interval | Far interval |
|---|---:|---:|---:|---:|
| 0.60%–1.06% | 21, 21 | 36, 35 | 50 | 49 |
| 9.35%–11.70% | 18, 17 | 33, 33 | 49 | 50 |

The [direct check](reversal.py) uses differences in the
original columns. The largest of the four sufficient risks
is below the left endpoint in each row. The smallest of
the four necessary risks one report earlier exceeds the
right endpoint. Every risk throughout each range therefore
gives the indicated first possible prefix.

Suppose each group converts report differences to durations
by one positive constant. Its fixed detector delay may depend
on the risk target and cancels between sends. If both rows
timed the same pair of arrivals in each group, the two ratios
of far to near duration would agree. Dividing the second by
the first cancels both conversion factors and gives
\((50/49)^2\). That rules out this identification of the
marks. Allowing a half-report change of detector delay in
either direction already permits a common interval of 49.5
reports in both groups. For example, take underlying arrival
lags of 10 and 9.5 near, 25 and 24.5 far. All detector waits
are positive. This example matches the marks alone.

## How long is the interval on another clock?

Use the one percent marks, including mistakes. These marks
are fixed by the disclosed controls and calibration. Selecting
successful answers could also select the meter errors.
For each sphere compare the interval between marks in the
far group with the corresponding interval in the near group.
Take the geometric mean across spheres. Call the result in
report counts \(G\). Use two separate readings.

* **Electric noise.** Subtract the preceding closing from
  each opening average. The field cancels. In each band
  compare the [squared sums and sums of squares](../registration/PERIOD.md#two-ways-to-time-an-interval)
  at risk 0.001 per ratio. Both use a common variance per
  unit duration within a sphere. The first estimate \(A\)
  permits changes of variance between reports. The second
  \(B\) assumes constant variance per report within each
  group and interval. The electric readings also enter
  the messages. The choice of marks uses no electric
  answers.
* **Moving hands.** Once the marks are fixed, restore both
  choices to reconstruct the hand settings. Keep a crossing
  sign only when its whole path from reset fits between
  the two marks and lasts at most 48 reports. A reset on
  the first mark counts. Assign it to the home carrying
  the hand just before its final report, even when another
  home reads the sign. Check the path origins against the
  other ends' words. Require all three corners of the home
  to lie in the same band. At the source use the two sending
  homes and the launch marks.

For each group use one low angle per report, common across
its selected paths. Use the Spindle high to low ratio
\((3+\sqrt5)/2\) and independent sign probabilities conditional
on the settings. The [angle test](../clock_drift/instruments.py)
compares each proposed angle's likelihood to the reference
at \(\pi/6\) at risk 0.001. Keep its full outer cover on
\([0,2\pi]\). The table bounds \(G\theta_{\rm far}/\theta_{\rm near}\)
using both covers, at combined risk at most 0.002. This
extrapolates the measured angles to the whole interval.
Extra turns and changes of rate on unsampled paths remain
open. Neither instrument supplies a second.

The joint meter gives the following results. Bounds round
outward. The first two samples together prompted the
[separate repeat](DESIGN.md#is-the-shorter-interval-reproducible)
fixed at `fee4ca4f2`.

| Pairs | \(G\) | \(A\) | \(B\) | Hand radians |
|---|---:|---:|---:|---:|
| 8 | 0.98258 | 0.7366–1.2509 | 0.9335–1.0114 | 0.9150–1.0690 |
| 3 | 0.96097 | 0.6251–1.4896 | 0.8873–1.0072 | 0.6759–1.2671 |
| 11 together | 0.97664 | 0.7682–1.2068 | 0.9323–0.9977 | 0.9137–1.0301 |
| 27 earlier | 0.97483 | 0.8465–1.1294 | 0.9557–0.9976 | 0.9357–0.9998 |

### Which result repeats?

Use the 14 standalone replays selected earlier for repeated
sends, plus two complete sets of 48 starts. The 14 were
selected from previous work. They cannot estimate how
often the pair occurs. The complete sets give six and seven
pairs. Of the remainder 81 have no pair and two have too
few reports. These histories were already available for
other questions, including [different decision rules](../registration/PERIOD.md#does-the-difference-repeat).
The 27 are disjoint from the 11.

The [repeat](repeat.json) gives first possible prefixes in
all 324 one percent comparisons. The additional reports
at the far group range from 11 to 21 for loops, 9 to 22
for electric and 10 to 21 for both. On L2-401093, contact
62 sends 00 at labels 2 and 38. The far joint reader
gets the first bit wrong. All 324 answers are correct by
report 48 after each send. The smallest two-sided residual
tail is 0.000528. A direct calculation also checks the
prefixes and decisions for both risks, both meter zeros
and the alternate arithmetic with the supplied zero,
1,944 comparisons in total.

**The shorter interval repeats for \(B\).** Even on the
repeat, dividing by \(G\) gives 0.9804–1.0234 for its
variance per report ratio. Equal rates per report explain
the difference. The less restrictive \(A\) allows equal
total intervals. The joint marks enclose 3,760 near and
3,262 far hand signs. The angular comparison just excludes
one at the stated calibration.

**That last exclusion is sensitive to arithmetic.** On
L2-315093, homes 105 and 107 send 10 on contact 310 at
reports 2 and 92. For the second send the independent
calculation changes the far joint prefix from 36 to 37
reports. This is the only one percent change among the
324 deadlines and answers. Keep the same observed signs,
electric reports and native hand settings. Reassign
the marks using the alternate forecasts. The upper
hand bound moves from about 0.99978 to 1.00020, allowing
equal angles accumulated between the marks. The \(B\)
interval becomes 0.9562–0.9981. The change is a test of
sensitivity to the forecast. Only the standalone arithmetic
generated these particular records.

## 2b · What could a late observer infer?

A message at fixed reliability becomes readable later at
the far band on every tested send. The time to read it
depends on the meter and on how much error the observer
accepts. An observer can test these statements on shared
records without assigning a cosmic date to either launch.

A frequency shift would need an independently calibrated
periodic source and a way to remove variations in detector
delay. An expanding volume would also require evidence for
how observers measure distances across directions and
locations. These paired marks alone establish neither
expansion nor a proper time standard. They give no estimate
of the age of the universe or a particle mass.

## Reproduce

Use the [field runs](../spectroscopy/README.md#reproduce-the-comparisons)
for the first 72 histories. Use the same clean standalone
Collider checkout at `5e1371f8276a9b01989c3dbc855c178da660f31d`
and the original Windows arithmetic for the 48 new L2 starts.
The seeds are 594093 to 641093 by thousands. All 96 replays
were verified. Manifest SHA-256 digests follow.

* Spindle `6888f455a64b992b2ca8b6bd7324a852fc033a8ed8f5ac450bfa2e862816874a`
* Loom `7fda2e4181b7aaaf1965c5c56242e5069c44e2ed9ff49f4b0f249b21a3c60f80`

The [earlier paired replays](../paired_signals/README.md#repeat-the-reading)
use standalone manifest SHA-256
`5347eb9c2259fffa69f0ed44a15348200a6ab58de5a8922f700dea83aed54d28`.
Use the two [angle archives](../registration/BLIND.md#reproduce)
and their pinned manifests for the other 96 starts.
Compare parsed results allowing floating point roundoff.

~~~sh
p=model.candidate_laws.unison_spindle.signal_time
python -B -m "$p.booking" temp/signals "$STANDALONE"
python -B -m "$p.results" temp/spectra temp/gap temp/signals "$STANDALONE"
python -B -m "$p.clock_readings" temp/spectra temp/gap temp/signals "$STANDALONE"
python -B -m "$p.reversal" temp/spectra "$STANDALONE"
python -B -m "$p.repeat" temp/native/javascript temp/validation temp/receivers "$STANDALONE"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/signal_time
~~~
