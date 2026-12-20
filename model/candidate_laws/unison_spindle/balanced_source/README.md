# Can a receiver identify a changed source after both loads rejoin?

**Yes, given the appointment chart, the other initial loads
and the measured opening differences.** In 76 new Level 2
experiments, observers 0 and 319 rank the right orientation
first on all 76 sets of outside loop readings. With an
ordinary pair also in contention, 72 clear the individual
evidence threshold. The electric readings alone resolve 57.
The source is one pair of loads with unchanged total.

**What happened to the clock?** Replacing just the carries
at crossings removes the predicted change in the hand signs.
A [separate comparison](METHOD.md) on 1,259,375 readings per
law excludes both proposed electrical clock conversions on
Spindle even with a separate calibration for each sending
home. Loom leaves three of the eight cases open. The final
law remains open.

[Source design](PLAN.md) · [Results and preparations](results.json)
· [Individual log ratios](margins.csv) · [Clock design](CALIBRATION_PLAN.md)
· [Clock results](calibration.json) · [Tests](test_source.py)

## 1 · What is changed?

For each of 96 new Level 2 starts the two receivers agree
on all active records. Keep the two laws separate. They give
identical fields on matched settings. Pooling tests the same
specified instruments on multiple preparations. It gives no
observer access to another simulation.

In the ordinary run, choose a pair that both see as their
first contact. Require two singles and an existing first
hand reading at each home. The [selection](panel.py) uses
only the openings and the change flags that follow the
contact in the first report. Prefer a first home with two
further single neighbours. This preference gives the
[four-home change](../../../../code/finite_screen_audit/README.md)
when possible. The pair alone suffices for the comparison.

Run the full Collider with 02 and 20 in turn at those two
addresses. Only the two input labels change. The same
draws produce equal opening differences in exact arithmetic,
since the two ends of a contact add the same local mean.
All three input pairs leave 11. The winning comparison
matters only for odd totals. By induction on the local
appointment order all later transactions coincide, and
so do all later stop decisions. Extra zeros and doubles
elsewhere ensure the first report occurs. The extra load
change creates no new trigger because both ends already
read the hand. It carries no hand across the chosen contact
because the total is even.

### Which reading can change first?

Let $g=\pm1$ be the gain at the lower address. The first
closing mean changes there by $g$. In the connection
equation the changed impulse adds $gY$ with
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. This commutes
with every block of the link. At the second report the
changed contact multiplies an incident loop's two traces by

$$
\exp(i\epsilon g/9),\qquad \exp(-i\epsilon g/6),
$$

where $\epsilon$ is the traversal direction. Both magnitudes
stay fixed. In particular the [statistical radius](../independent_rim/README.md)
based on the magnitude of the doublet cannot see this first
phase change in its conditional mean. On that report the
gradient uses the rotated loop and can change neighbouring
links for the third report.

A hand begins at preparation or its most recent reset. At
equal contrasts it receives the same free turn and the same
port pulses on its path. Every crossing ends at a home that
must read and reset at that report. A hand that has no
crossing on its final report therefore has none since its
last reset. Its sign probability is unchanged. For a moving
hand, substituting the ordinary carries at its crossings
restores the ordinary prediction. These are statements about
the law, tested with coupled draws. The [Lean identities](Change.lean)
cover the first split, a path through identical used carries,
and the rotation of the trace.

## 2a · What can one receiver identify?

The [extra experiment](prepare.mjs) uses 02 at even sample
indices starting at zero and 20 at odd indices. Its closing
and loop meter draws use a new stream seeded by the booking
and 953. The active hands use stream 638953 for Spindle and
637953 for Loom. Every generation uses the native law to
consent and final delivery. A second generation checks every
file byte. Each arm has two verified receipts. Neither the
matched draws nor the two copies count as independent answers.

The [primary comparison](measure.py) uses up to 24 reports
or settlement. Predict the conditional means from opening
contrasts and transactions and withhold the extra experiment's
answers. For the electric and loop readings the log score is
minus the sum of squared residuals divided by six up to a
common constant. For hands use the sum of the log probabilities
of the observed signs. On the outside channels exclude every
contact touching either source home, every ring containing
either home and both homes' signs. These are separate panels.
A hand arriving elsewhere may have crossed a source home.

The [additional decoder](masked.py) checks whether the same
source comparison can be made from one delivery alone. Give
the receiver the pair, appointment chart, opening loads
everywhere else and measured opening differences throughout
the window, including those at the source. Hide the source
loads, all transaction words, all opening averages and the
booking index. For each proposal predict the splits, hand
routes and readings. The receiver scores the outside answers
before the preparation label enters the comparison. The
protocol discloses the law and pair. This is classification
given settings, with a deterministic assignment to the
extra runs. It is not a forecast made before the later
settings arrive.

### What would refute a proposal?

The primary comparisons use the new answers only, with the
prepared orientation in the numerator. The four outside
channels compare it with 11 and its reversal. Each hand
also compares fixed turns to two electrical conversions.
Use the [declared cutoff](PLAN.md) $\log 2000$ for these
twelve tests, with the source homes as descriptive controls.
For each fixed competing conditional law the expected ratio
under that competitor is one. Markov's inequality and a
union bound suffice, including when comparisons share data.
The case counts below are a follow-up check. Declare a
single outcome resolved when its likelihood exceeds **each**
competitor's by a factor above $2\cdot96\cdot4/0.01$.
This allows either wrong candidate to win on any channel in
a separate family of tests under the detector assumptions.
Treat differences within $10^{-6}$ log units as ties in
the simple rankings.

### What reached the receivers?

Use the standalone [Spindle](../README.md) and
[Loom](../../unison_loom/README.md) laws on starts 5106093
through 5201093 by thousands. The SHA-256 digest of the
manifest of all 648 runs is
`ffb9f2e899eb4942add7adfcb8ab5e3b95de3853a32f6e696297e08772fbb37b`.
All runs reached consent. Twenty starts have no eligible
contact. Of the 76 eligible pairs, 20 also have the four
initial singles. For example, on L2-5122093 home 29 and
its first partner 31 start at 02 in the extra run. The two
other neighbours of 29 start at one.

The matched runs have the same later transactions, triggers
and stopping decisions throughout. The largest discrepancy
in opening differences is below $3.56\,10^{-15}$. Through
report 24 or settlement, both trace magnitudes stay fixed
on report two to within $1.78\,10^{-15}$ in the predicted
means. Both incident loops turn on each of the 152 changes.
On report three at least one doublet magnitude changes by
more than $10^{-8}$ in all 152. These statements compare
conditional means. The independent instrument tests below
use actual readings.

| Outside instrument | Readings | Log ratio against 11 | Against reversal | Cases ahead of both | Resolved |
|---|---:|---:|---:|---:|---:|
| Loop components | 1,128,120 | 4,062.83 | 7,551.24 | 76 | 72 |
| Closing contacts | 847,875 | 1,726.52 | 3,180.34 | 75 | 57 |
| Spindle hand | 102,217 | 338.28 | 589.82 | 71 | 5 |
| Loom hand | 102,217 | 296.63 | 624.51 | 65 | 4 |

There are no wrong decisions above the individual threshold.
The prepared orientation beats its reversal in 76, 76, 74
and 73 cases respectively. The [table of margins](margins.csv)
preserves weak and reversed rankings. Columns labelled
`rate` refer to the loop meter. Both scores in each pair
are for the prepared choice against the named competitor.
The largest difference between the single-delivery and
matched log ratios is below $1.07\,10^{-10}$. The comparison
is conditional on the openings throughout the window.

Of 103,039 hand readings per law, 3,249 came from hands that
stayed at home. No standing sign changed with matched draws.
Across both changes relative to 11, 1,206 moving signs changed
outside the source on Spindle and 1,214 on Loom. Restoring the
ordinary carries recovers every nominal probability within
$1.89\,10^{-15}$. On the extra outside readings the fixed
turn beats the proposed endpoint clock by 28.97 log units
using the preceding impulse and 41.35 using the current one
on Spindle. Loom gives 9.94 and 9.02. These four comparisons
keep the nominal absolute calibration. The [larger test](METHOD.md)
releases both reference angles but restricts the readings
to one turn since preparation or reset.

## 2b · What is shared?

Both receivers can recover the same finite history of the
transfer and its field response. The standing-hand result
holds for the specified resets, contrasts and turn. The
outside detector response has a surface explanation with
unchanged free turns. A gravitational interpretation would
need an independently calibrated clock or range comparison
beyond that response. Fixing load and observing a temporary
equality of trace magnitudes leaves equal proper volume
unproved. There is no identification here of the electrical
impulse with stress, of a moving sign with a particle or of
a report count with proper time.

## Replay

For the new experiment use a clean checkout of the
[standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at `5e1371f8276a9b01989c3dbc855c178da660f31d` as `$LDC`.
The [generator](panel.py) uses [this preparation](prepare.mjs).
Use new output directories. Keep the four earlier
[paired archives](../contact_phase/README.md#replay) for the
[calibration analysis](METHOD.md). The source run and earlier
calibration analysis are independent commands.

~~~sh
p=model.candidate_laws.unison_spindle.balanced_source
python -B -m "$p.panel" temp/balanced "$LDC" --workers 4
python -B -m "$p.measure" temp/balanced --workers 4 --out temp/source.json --table temp/margins.csv
python -B -m "$p.exposure" temp/contacts temp/relays temp/shared temp/meetings temp/one --workers 3
python -B -m "$p.calibration" temp/one --out temp/calibration.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/balanced_source
lean model/candidate_laws/unison_spindle/balanced_source/Change.lean
~~~
