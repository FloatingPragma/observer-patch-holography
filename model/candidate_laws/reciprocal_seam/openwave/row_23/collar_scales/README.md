# Row 23 · Does the colour coupling read on collars of three sizes vary with collar size?

**Outcome N of the pre-registration, the outcome that counts against the row:** on the complete Level 2 sphere the colour coupling that owners read with one fixed reader is zero within resolution on collars of 2, 7 and 19 owners, and the three readings do not differ within resolution. The held-out scale reads the forecast. The Gauss control reads one electric coupling at all three scales, and the reader resolves a planted contact coupling at 14.09 standard errors. **The record proposes Open** for OW-23 on Reciprocal Seam, release `20261203-electric-seams-v1`. The expected OpenWave mark is 🚧.

[Pre-registration](prereg.json) · [Receipt](collar-scales.json) · [Computation](collar_scales.py) · [Tests](test_collar_scales.py) · [Solution sheet with experiment E23](../../solutions/row_23.md) · [Audit of 10 December 2026](../../AUDIT_20261210.md)

## Question

OpenWave tests row 23 as "coupling varies with scale (onset at the core radius)" ([`MODELS.md` at `43a8491`](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#simplest-test-per-criterion)). The words in brackets place the onset in a soliton picture. By the [maintainers' answer](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows) a mechanism or a route that a test names is not required. The reading is a coupling that named observers measure at several scales and find to vary with scale.

The observable has three clauses and one location phrase.

| Clause | As readings of named observers |
| --- | --- |
| 1 · A coupling | One strength of an interaction of the law, read by the owners of a collar as a ratio of their own records with one fixed reader. |
| 2 · At several scales | The same reader on collars of two sizes at least. The owners read the size from their own enrollment records. |
| 3 · It varies | The readings differ beyond the reader's resolution, a held-out scale follows from the smaller ones, and the variation belongs to the coupling. Pair counting, boundary length and the range of a contact term are excluded by controls. |
| Location · Onset at the core radius | The scale at which the variation starts, against an independently read core size. A route phrase; under a stricter split it is a fourth clause. |

This experiment is the minimal experiment E23 of the [solution sheet](../../solutions/row_23.md) in its smallest form: the edge-sector coupling of colour pairs on collars of three sizes, with the largest held out.

## What the existing records show

| Clause | Record | Finding |
| --- | --- | --- |
| 1 | [Row 12, unselected colour pairs](../../row_12/README.md) | On commissioned Level 202 copies the antisymmetric weight of a colour pair at one contact is 0.3304 with the interval [0.30525, 0.35556]. The multiplicity value 1/3 lies inside. One scale, zero coupling within the interval. |
| 1, 2 | [Tagged profiles, section 23](../../experiments/tagged_profiles/README.md) | On shot 0 the collars of 7, 12 and 19 owners with exactly three colour stocks admit no common heat parameter. That record is Open. Its replay verifies. |
| 1 | [Fractional endpoints and `ColourBlind.lean`](../../premises/fractional_endpoints/README.md) | No registered seam comparison writes or reads a colour label (`no_colour_written`, `run_class`). |
| 1, 3 | [Colour string tests](../../row_12/colour_string_tests/README.md) and [colour spectroscopy](../../row_22/COLOUR_CHANNEL.md) | The material meter commissioned beside the law reads a singlet and octet contrast of 3/4 at one contact and exactly 0 at two to seven contacts. Both replays verify. |
| 1 | [Electric seams of the specification](../../../SPEC.md#electric-seams) | The charge read on a closed cut equals the enclosed charge on every cut. The audit reads this as the seam rule. |
| Location | none | No record reads an onset against a core size. |

No existing record holds a coupling read at two scales with a resolved difference.

## Observers and readings

The object is the complete Level 2 sphere of the release (320 owners, 411 enrolled seams, run manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`), settled by the ordinary primary service and read before any booking. Shots 0 to 63 are 64 separately prepared copies with the same primary history. Shot 0 is the archived cohort. The others are rebuilt from the kernel's hash draws by the [registered reconstruction](../../experiments/held_reference_class/sphere_arms.py). The 64 shots hold 8,500 colour stocks, between 117 and 148 per shot.

- **Each owner** reads the level of its own settled stock by the release's sharp read ([`single_charge`](../../../coupled/electric_run.cpp#L77)). A colour stock is a load-one stock at level 1, 2 or 3.
- **Two owners that both hold a colour stock** read the odd outcome of the exchange comparison (I − S)/2 on fresh copies of their sharp word. Its probability is 1/2 for unlike levels and 0 for like levels. The recorded reading is this exact probability. The archive holds no sampled outcome of this joint instrument.
- **The owners of a collar** pool these readings over all pairs of colour stocks inside the collar. With u the unlike fraction, the antisymmetric weight is p_a = u/2. For k colour stocks the total colour of the sheet's reader has C₂ = 4k/3 + Σ(S_ij − 1/3) over the pairs ([colour binding](../../../particles/COLOUR_BINDING.md)), so the pooled pair reading is the first moment of that reader and exists at every collar size.
- **The coupling** is the two-stock form of the [edge-sector law](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1795) p_R = d_R exp(−t C_R)/Z for the antitriplet (d = 3, C = 4/3) and the sextet (d = 6, C = 10/3): t = ½ ln(2 p_a / (1 − p_a)). The multiplicity value p_a = 1/3 reads t = 0. With the identification t = g² A / 2 of the sheet, g² = 2t/A, and A is the number of owner cells of the collar.
- **Collars**, fixed from enrollment before any colour read: scale A, the two owners of each enrolled seam; scale B, each owner with its 7 nearest owners by enrolled distance and owner ID, itself included; scale C, the same with 19 owners, held out.
- **Resolution**: a delete-one-shot jackknife over the 64 shots, with one threshold of 3.5 standard errors for every comparison.

The row is static. Every reading is taken on the settled record of each owner, and no clock comparison enters.

## Criteria

The [pre-registration](prereg.json) was written before any pair, cut or planted reading was computed. The script holds its SHA-256 and the test compares it.

- **Forecast.** Each load-one stock is the data half of a maximally entangled five-level preparation with its own held reference ([specification, step 1](../../../SPEC.md#material-repair-and-booked-measurements)), so its level is an independent equiprobable draw. With `ColourBlind` the colour state on every collar is maximally mixed: p_a = 1/3, t = 0 and g² = 0 at every size.
- **Held out.** The script reads A and B, writes two forecasts for C and reads C afterwards. F_const is one coupling at every scale, the weighted mean of g² at A and B. F_run is the one-loop form in the logarithm of the collar area through A and B. F_run is defined only when both readings are resolved, have one sign and differ.
- **Outcome for the row.** R1: t is resolved at A and at B. R2: g² differs between A and B. R3: g² at C agrees with F_run and is resolved from F_const. R4: the coupling of pairs at one enrolled separation of 2 to 8 at least is resolved, so the variation is carried by more than contact pairs counted into larger collars. R5: every control passes.
- **Outcome against the row (N).** t is within resolution of zero at A, B and C, and the three differences of g² are within resolution of zero: a coupling that is constant across the scales within the reader's resolution.

## Result

| Scale | Owners per collar | Collars | Pairs | Unlike pairs | p_a | t | t over its standard error | g² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 2 | 411 | 4,606 | 3,046 | 0.330656 | −0.00604 ± 0.00641 | −0.94 | −0.00604 ± 0.00641 |
| B | 7 | 317 | 72,878 | 48,508 | 0.332803 | −0.00119 ± 0.00377 | −0.32 | −0.00034 ± 0.00108 |
| C, held out | 19 | 317 | 578,718 | 386,179 | 0.333650 | 0.00071 ± 0.00225 | 0.32 | 0.00008 ± 0.00024 |

| Difference | Value | Over its standard error |
| --- | ---: | ---: |
| g² at A minus g² at B | −0.00570 ± 0.00591 | −0.96 |
| g² at A minus g² at C | −0.00611 ± 0.00637 | −0.96 |
| g² at B minus g² at C | −0.00042 ± 0.00092 | −0.45 |
| g² at C minus F_const (F_const = −0.00050) | 0.00057 ± 0.00100 | 0.57 |
| g² at C against the forecast 0 | 0.00008 ± 0.00024 | 0.32 |

F_run is undefined, since neither A nor B is resolved. The coupling of distinct pairs at one enrolled separation d reads t over its standard error of −0.94, 1.31, −0.33, −0.57, 0.25, 0.24, 0.85 and 0.02 for d = 1 to 8, with standard errors between 0.0031 and 0.0070. Shot 0 alone holds 65, 1,008 and 8,420 pairs and reads t of −0.041, −0.069 and −0.014 with no standard error.

R1, R2, R3 and R4 are false. R5 and N are true. The outcome is N. No native ratio exceeds 1.31 in magnitude, so the outcome is the same at every threshold above that value.

## Controls

| Control | Requirement | Reading | Passes |
| --- | --- | --- | --- |
| K1 · Gauss, must not vary | On shot 0 the facing owners of every collar sum their outward seam readings on the registered field. The electric coupling of a scale is the sum of absolute cut readings over the sum of absolute enclosed charges. | Every cut equals its enclosed charge on 411, 317 and 317 collars. The sums are 1,469, 3,240 and 6,700 thirds on both sides. The coupling is 1 at A, B and C. | yes |
| K1w · Weakened Gauss reader, must fail | The same sum with one boundary seam left out. | It differs from the enclosed charge on 401, 314 and 315 collars. | yes |
| K1b · Static potential (supplied field) | In the minimum-norm field of a unit probe at the collar centre, the potential steps across the boundary seams sum to 1 per unit charge. | The sum is 1 within 1e-9 on every collar. The mean number of boundary seams is 3.452, 6.792 and 11.085, and the mean potential step per seam is 0.3052, 0.1545 and 0.0940. | yes |
| K2 · Planted contact coupling, must be resolved | Matched contact pairs are drawn unlike with probability 5/6, the two-stock Gibbs preparation of t = ½ ln(10/7) = 0.1783. Every other pair stays independent. | See the table below. | yes |
| K3 · Release binding | Shot 0 reproduces the archived cohort and holds 125 colour stocks at 223 load-one homes. All 64 shots pass the charge assertions of the reconstruction. | 125 of 223; 64 shots. | yes |
| K4 · Colour names | Each permutation of the three colour names leaves every count unchanged. | Test file. | yes |

| Planted reading | Pairs | Matched pairs counted | t | Exact expectation of t | t over its standard error | g² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Matched pairs alone | 2,617 | 2,617 | 0.1925 ± 0.0067 | 0.1783 | 28.56 | |
| A | 4,606 | 2,617 | 0.1035 ± 0.0073 | 0.1032 | 14.09 | 0.1035 |
| B | 72,878 | 12,382 | 0.0323 ± 0.0036 | 0.0315 | 9.05 | 0.00924 |
| C | 578,718 | 39,632 | 0.0145 ± 0.0019 | 0.0128 | 7.69 | 0.00153 |

The matched pairs read the planted value within 2.10 standard errors. The planted g² at A and at B differ by 13.90 standard errors of the difference. The three collar readings agree with their exact expectations within 0.04, 0.23 and 0.91 standard errors. By separation the planted coupling is resolved at d = 1 at 14.09 standard errors and stays within 1.92 standard errors of zero at d = 2 to 8.

## What the result decides

**The colour coupling of the registered law reads zero at every tested scale.** On the edge-sector route of the sheet (links 5 and 6), three collar sizes and eight separations give no resolved coupling, and the held-out scale reads the forecast. The zero follows from two declared pieces: the preparation gives every stock an independent equiprobable level, and no registered seam comparison reads colour. Ordinary service returns this reading on every copy of the registered preparation. Link 6 of the sheet stays open on this route, and the route stops on its stated domain: sharp colour words of the registered preparation under ordinary service.

**A variation of the pooled collar reading alone would be geometry.** The plant holds one fixed coupling on contact pairs with no dependence on collar size. Its pooled g² falls from 0.1035 at A to 0.00924 at B and 0.00153 at C, resolved at 13.90 standard errors, through the count of pairs inside a collar and the division by the area. The separation table shows the plant for what it is: resolved at one contact and zero beyond. A claim for the row therefore needs R4 and a calibrated area in addition to a difference between collars.

**The electric coupling is one number at every scale.** The Gauss reading is 1 on every collar, by the seam rule. The potential step per boundary seam falls from 0.3052 to 0.0940 as the boundary grows from 3.452 to 11.085 seams, and the sum over the boundary stays 1. A potential difference per unit charge between closed cuts varies with the boundary length of the cuts and with nothing else. An electric variation needs matter that the field acts on (PR-161).

**Grade.** The record proposes Open: no clause of the observable is shown. Clause 1 has a reader and a reading of zero. Clause 2 has three collar sizes in owner counts with no calibrated area (PR-17). Clause 3 has the adverse outcome N. The location phrase has no record. The expected OpenWave mark is 🚧.

**The strongest case for Partial.** The OpenWave ⚠️ of column M5 on this row rests on a classical core form factor that its own cell states is no renormalized coupling. The material meter on this law reads a colour contrast of 3/4 at one contact and exactly 0 at two to seven contacts: a colour-dependent strength that one reader takes at seven separations, with an onset at one contact. Interval Echo holds Partial on this row with fixed contact couplings at two cutoffs. The reader of this record resolves a contact coupling of that kind at 14.09 standard errors, with a held-out scale and controls.

**The case against it, which this record follows.** The meter is commissioned beside the law, and its exchange term carries one written coefficient of 1/2 on every seam. What changes with separation is whether the two stocks touch. The coupling is the same constant wherever they do. That is the range of a contact term, and the plant shows that this reader tells such a range from a coupling that varies. The audit of 10 December read row 22 as Open with the same contact record on file: the measured work is the same for every colour. Here the measured coupling is the same at every scale: zero, by declaration. A reader that returns zero shows no part of the observable.

## What is not addressed

- A colour interaction that acts on the code (PR-54), and the second arm of E23, a Wilson-loop coupling on a planted colour link at two plaquette sizes.
- A seam field that acts on charged matter (PR-161), the premise of any electric variation by screening.
- Joint preparations other than the registered one. The forecast covers every joint reading of the data halves of the registered preparation. The computation covers sharp words.
- A physical area or momentum for the collars (PR-17, PR-160), the one-loop chain of the gauge paper (PR-37) and the family count (PR-36).
- Spheres other than Level 2, and the location of an onset against a core size.

## Replay

From the repository root. `--verify` recomputes every reading, compares it with the receipt and writes nothing. `--archive` adds the check of the run manifest on the mounted release.

```sh
python=~/.pyenv/versions/3.13.7/bin/python
row=model.candidate_laws.reciprocal_seam.openwave.row_23.collar_scales
OPENBLAS_NUM_THREADS=1 $python -B -m $row.collar_scales --verify
OPENBLAS_NUM_THREADS=1 $python -B -m $row.collar_scales --verify --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
OPENBLAS_NUM_THREADS=1 $python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_23/collar_scales
```

The existing receipts that carry the assessment replay with:

```sh
OPENBLAS_NUM_THREADS=1 $python -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.tagged_profiles.check "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations" --verify
OPENBLAS_NUM_THREADS=1 $python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_22.colour_channel --verify
OPENBLAS_NUM_THREADS=1 $python -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.colour_string_tests.separation_work --verify
```
