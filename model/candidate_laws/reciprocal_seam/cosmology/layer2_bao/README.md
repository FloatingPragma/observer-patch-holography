# A late observer's first angle-and-line test

Level 202 remains fixed. The target is what an emergent survey observer can
compare on its own clock, not what a globally settled state contains. For a
pair of identified emitters, retain the two bearings in the same receiver
frame, the received and reference line value for each emitter, and the
association between the two records. Take their bearing dot product and the
larger-to-smaller ratio of the two normalized wavelengths. These are
monotonic equivalents of angle and absolute log-wavelength separation. No
distance conversion or universal time zero enters.

## One result on the current electric release

A bounded test uses observer 0 (offset **1597151118**), the target
**1597151106**, and references **1597151119** and **1597151113** at observer
0's own fourth productive update. These are native landmark addresses on
the latest Level 202 archive, not identified galaxies or a late astronomical
epoch. The reserved pair is the target and the first reference.
The [fixed design](DESIGN.md) uses two supplied optical completions with the
same 171 finite order comparisons and the same assigned central elapsed
duration in chart units. Even the hypothetical optical readings of the two
stationary references coincide: pair angle **119.378°**, normalized
wavelengths both **1**.

| Supplied optical interpretation | Reserved pair angle | Larger-to-smaller wavelength ratio |
| --- | ---: | ---: |
| Flat chart, stationary target | 120.311° | 1.000000 |
| Flat chart, raised and receding target | 116.778° | 1.018057 |

The first and second rows go to opposite sides of both registered cuts:
bearing cosine \(-12/25\) (angle 118.685°) and wavelength ratio \(101/100\).
These bin decisions follow from rational inequalities, not the printed
rounding. An independent optical comparison with about 1° angular and
0.008 absolute wavelength-ratio error would distinguish the two supplied
examples at their displayed centres. This is an instrument target, not
measured precision.

The replay checks the two archive manifests, reconstructs the finite
order and checks every pair in both completions. For each hypothetical
line it solves a past-null emission equation and measures the wave covector
against the emitter's and receiver's local observers. Both reference
emitters are supplied with the same calibrated line. The second model
changes only the target's position and velocity. The differing optical
outputs do not say that either supplied geometry is realized. They prove a
specific, finite underdetermination: **the retained ordering and the
matched reference calibration do not determine even the reserved pair**
within this class. This does not rule out another observer instrument or
anisotropic readout on the same law. [Machine receipt](pair-forecast.json)
· [Source](pair_forecast.py)

## Which real signals help, and which do not

On a separate post-repair chart of the same electric release, the Rank 49
work receiver at offset 1557806886 responds to a pulse from the birth at
1557806150/1557806151. Neither end of that birth nor the work receiver has
an acquired terminal clock hand on the pulse preparation. The hands that
do appear belong to a different pair of bookings. A clock separately
driven once per field step is useful for identifying temporal modes, but
does not calibrate the transmitted line against both local proper clocks.
The quiet field propagator also preserves the temporal phase of any single
mode present at both stations while changing its amplitude. An absent
mode or changed mixture is not a redshift of an identified line.
[Native field response](../../openwave/row_30/COLLECTIVE_RESPONSE.md)
· [Matched clock evidence](../../openwave/row_27/FIELD_CLOCK_ENDPOINTS.md)

A separate calibrated field control on the same aperture already separates
two angular *chart phase* settings with indistinguishable source and axial
reads. A reserved oblique receiver reads \((-216,-216)\) or
\((+216,-216)\) in its registered complex basis. Rebooking all gateways
adds repeat reads and checks the assigned cadence frequency; it is a
distinct arm, and a chart momentum is not a received sky bearing.
[Native pair-of-modes experiment](../../openwave/row_29/paired-wavefront.json)

## The finite bridge and the next deciding comparison

[PairReadout.lean](PairReadout.lean) proves when a decoder exists and
carries uncertainty to the weighted pair counts. In plain language, if
two histories that give an observer identical retained records can put
the held pair in different bins, there is no decoder for those bins from
that record alone. Matching both bearing and wavelength distributions is
not enough either. A four-source control proves that permuting which
spectrum belongs to which source can preserve both marginals and change
the joint histogram. Calibrated joint readings suffice, and interval
readings give count bounds without assuming independent galaxy pairs.

1. **Qualify the missing native optical readout.** On the current law,
   book a repeated identifiable emission and a receiver that records the
   same signal's direction and line ratio. Keep a parked arm, an
   emitter-specific switch, and two reference sources with independently
   checked relative clocks and bearings. Preserve non-detection,
   multiple arrivals and reference-line identity. Separate delivery
   cadence from propagation and source time. A new detector does not
   change the electric update law and should be declared separately.
2. **Predict a fresh source combination.** Freeze the source selection,
   frame, time window, calibrated line and prediction before inspecting
   the new receiver rows. Let the registered paired readings, or a finite
   implication from the measured premises, resolve the two gates.
   Two example completions above are design controls, not a held-out
   observational pass. The existing archive does not disambiguate them.
3. **Then predict the population feature.** A BAO peak is a pair excess,
   not the separation of one pair. The source law must identify the
   correlated tracer population, its emission and selection, and the
   transport to a late receiver. Predict an excess over mock/random
   pairs in fixed angle and spectral-gap bins for an independent tracer
   or epoch. Reuse the mask, selection, weights and covariance. Hold out
   a sky comparison before calibrating any OPH transfer. No assumed
   acoustic ruler is needed to state the observable-space test.

DESI's DR2 distance ratios are compressed template-fit results, not raw
source pairs. DESI's public DR1 catalogues and matching randoms can test
an angle/redshift estimator. They overlap DR2 and do not make a new
observational holdout for a model tuned on DR2. As of 2026-12-04, DESI
lists DR1 as the latest full catalogue release, and the DR2 BAO chains
are public. Examples from BOSS have extracted angular or radial BAO
from measured angles and redshift spacings. They are useful estimator
controls, not predictions from OPH.
[DESI measurement method](https://arxiv.org/html/2503.14738v3#S3)
· [DESI public releases](https://data.desi.lbl.gov/doc/releases/)
· [Radial observable-space example](https://arxiv.org/abs/1808.10695)
· [Angular observable-space example](https://arxiv.org/abs/1607.03144)

## Reproduce locally

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
study=model.candidate_laws.reciprocal_seam.cosmology
python3 -B -m "$study.causal_four_step_audit" "$archive" --verify
python3 -B -m "$study.layer2_bao.pair_forecast" "$archive" --verify
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_27/field_clock_endpoints.py \
  "$archive/level202-r7904" --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/cosmology/layer2_bao/PairReadout.lean)
~~~

No new full or large slice simulation was run. The missing inputs are
receiver-side optical records of identified signals and a calibrated
source-pair law, not more native first-arrival entries.
