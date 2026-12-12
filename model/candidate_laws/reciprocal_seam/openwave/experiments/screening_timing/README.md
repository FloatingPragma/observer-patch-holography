# Which electric timing do the ten receivers see?

**One measurement distinguishes two timings on the same guide.** With no
extra turn, a pattern making two cycles around the guide loses more than
half the uniform screening strength at E²/36. It retains more than half
at E²/18. After a turn in either direction both timings lose more than
half at that same pattern. A second comparison on a single contact tells
the two timings apart without using the screening measurements.

[Design and prior information](DESIGN.md) · [New finite drives](bank.py) · [Terminal records](records.json) · [Reader](compare.py) · [Comparison](comparison.json)

## Who pays the work?

On Level 202 the writer at 1557806904 sends one colour along an enrolled
route and reverses the excursion after a short interval. A single lower
carrying −3 in electric thirds can move around the ten contacts. At the
end, 1557806171 sends a second colour to ask what one bond exchange costs.
Each bond uses a fresh copy. Compare that price against the price without
the first writer. Repeat with the lower parked. This gives the fraction of
a write that survives. Screening is the fraction removed. All ten positions
and every winding inside the cutoff count.

These are simulated mean prices. The [prior weak calculation](../../row_23/spatial_screening/exposure.json)
was known. It supplied the predictions tested below. This separate bank
evolves the full finite excursions at **both** timings without calling the
earlier drive or the weak predictor. The [route and meter checks](../../row_23/spatial_screening/PROBE.md)
are reused and rerun. The decoder constructs the response from work
records before it reads the predictions.

| Phase per exchange action | Extra turns | Uniform | 1 cycle | 2 cycles | 3 cycles | First half bin |
|---|---|---:|---:|---:|---:|---:|
| E²/18 | 0 | .154171 | .131939 | .087312 | .051975 | 3 |
| E²/18 | ±1 | .380499 | .293997 | .150845 | .068357 | 2 |
| E²/36 | 0 | .199261 | .151091 | .074243 | .032446 | 2 |
| E²/36 | ±1 | .390010 | .259815 | .095912 | .033717 | 2 |

Entries give the fraction removed at a fixed rise time, averaged over the
two spatial phases where distinct. At zero turn compare .087312 against
.077085 and .074243 against .099630. The comparison changes sign even
though the contacts, pulse schedule and work unit stay fixed. The initial
lowest preparation is recomputed at each timing and bias. A change in
timing thus also changes which initial distribution is prepared.

## A separate reading of the rate

On calibration copies use the first contact 1557806850–1557806145 alone.
A neutral against a vacancy registers transfer probability sin²(t/2),
so the three comparisons give t = 1, 2, 3 in exchange action on the
first monotone branch. Repeat with the lower initially at the first
holder and no turn. The squared electric readings differ by 9 after
one transfer. At electric divisor d the diagonal difference is 9/d.
Off-diagonal exchange is −1/2. Diagonalizing this two-position system gives

    Ω² = 1 + (9/d)²
    P(t) = sin²(Ωt/2) / Ω²
    P(2) / (4 P(1)) = cos²(Ω/2).

On the declared branch 0 < Ω < π, positive detuning, the first two
charged comparisons determine d. The third is held out.

| First probability | Second | Inferred d | Predicted third | Observed third |
|---:|---:|---:|---:|---:|
| .225020 | .646909 | 18 | .791002 | .791002 |
| .228634 | .692373 | 36 | .940606 | .940606 |

These calibrations use separate copies and share the supplied timing
of their bank. The one-contact comparison can identify either assignment
without adjusting the time to place the crossing. It cannot determine
which assignment an uncommissioned release realizes. The probabilities
alone also leave the sign of the detuning ambiguous.

## Drive, controls and sensitivity

Use the [previous spatial protocol and reflection proof](../../row_23/spatial_screening/PROOF.md).
Let D be 2000 or 4000. Over 64 exchange actions, each of 512 intervals
contains a centered excursion for exp(−0.2u)/(8D) actions, where u is the
remaining time at the midpoint. Resolve each width by its neutral-hand
probability rounded to units of 10⁻²⁰. Evaluate the entire hopping sum
with each actual shifted electric diagonal during its dwell, including the
same divisor as the undriven evolution. Evolve a blank in parallel. A
final immediate write occurs with probability 1/D, independent of the
address. This adds the direct signal. A parked copy has unchanged
occupations and supplies its calibration.

The terminal price in common work units is W = (1−2E)/18. A direct write
E → E−1 changes W by 1/9. Thus 9D times the mean price difference
returns the written prefix when the lower is parked. The factor 18 here
is the common terminal work calibration even for d = 36. No fitted gain
enters the comparison. Store the means of 18W to 10⁻¹². Use twice the
D = 4000 response minus the D = 2000 response to cancel the leading
width correction.

Subtract successive prefixes to recover single-link responses. Reuse
prefixes 1, 2, 4, 5, 7, 10 and reflected opposite-turn responses for
the missing prefixes. This superposition uses the weak limit. At finite
dose it is a decoder to check. Prefixes 6 and 9 test the reconstruction.
For input link i and output j multiply the removed fraction by
cos(2πk(i−j)/10)/10 and sum over i,j. This records the mean over spatial
phases and allows mixing. It does not imply that every phase responds
equally. Use the first k > 0 at or below half the uniform reduction.

* Both finite doses, both cutoffs and both turn signs gave the same
  respective crossings. Every tested half threshold has margin above
  .0102 through its crossing. Each parked calibration recovered the prefix.
* The largest held-route discrepancy after extrapolation was below
  4.3 × 10⁻⁸. Moving the cutoff from 24 to 32 changed the reported
  reductions by at most 2 × 10⁻⁹ at nine decimal places. The largest
  difference from the prior timed predictions was below 1.52 × 10⁻⁶.
* Stored price rounding alone contributes at most 5 × 10⁻⁹ per
  extrapolated prefix, from (2·4000+2000)·10⁻¹²/2. Reflection and
  differencing multiply this by at most four. Summing the absolute
  Fourier weights multiplies it by at most ten. The half comparison
  therefore changes by at most 3 × 10⁻⁷ from price rounding. This excludes
  evolution errors and sampling noise. The cutoff and dose comparisons
  are numerical checks. No finite-shot precision is claimed.

## What this closes

The two specified timings now have separate driven records for the
[spatial comparison](../../row_23/spatial_screening/README.md). The
crossing shift with one extra turn depends on the choice. Counting
cycles on ten contacts supplies a spatial comparison within this guide.
No propagation speed converts that count to a physical threshold here.

The commissioned source uses the rank-49 lower branch at 1557806150
with probability 1/2, balanced returns and the lowest preparation.
Other bonds and the face advance are parked. Release
`20261203-electric-seams-v1` at Level 202 radius 7,904 has manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The archive authenticates the enrolment through the committed extracts.
It contains no observation selecting the applied exchange or electric
duration. [Other mobile inventories](../../row_23/charged_sectors/README.md)
can give different lines and response strengths. The tested one-lower
sector supplies no result for a mobile colour, a mixture or an unfiltered
vacuum. For [OW-23](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
the interaction, physical scale and onset independent of the preparation
remain open.

## Replay

Run from the research repository with NumPy and SciPy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.experiments.screening_timing
d=model/candidate_laws/reciprocal_seam/openwave/experiments/screening_timing
python3 -B -m "$m.bank"
python3 -B -m "$m.compare" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_screening_timing"
~~~
