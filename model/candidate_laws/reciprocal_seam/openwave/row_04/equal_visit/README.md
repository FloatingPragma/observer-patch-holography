# Can one contact launch a quantum without tuning a phase?

**[Two launches as a reference](../paired_receiver/README.md)** · A four-cell comparison dispenses with the supplied waveform. A 13-record stagger also rejects a shared freeze.

**Yes, with a low preparation rate.** Exchange two charges once between equal visits to the two ends. A local outcome recorded before release prepares radiation. On the four complete charts 8,605 of 8,974 contacts can launch this way. The 369 bridges never do. Averaged over all contacts and both directions, the success probability is **0.15117% per attempt**. Conditional on that outcome, the simulated detector gives a lower bound of **95.80%** for exactly one quantum in the independently predicted packet and none elsewhere, at every available free comparison.

A [bound independent of the particular layout](PROOF.md) exceeds **94%** on every eligible contact in the stated class. No frequency, coupling, loop, return time or detector result selects the launch site. The exchange and terminal source reading are booked operations. The conclusion concerns the persistence of a prepared radiative particle. It leaves autonomous motion of a massive stock and binding open.

**[Can a yes or no reading replace the packet sorter?](BINARY.md)** A calibrated reference at one power suffices. The bound exceeds 95.19% over every launching contact. After 13 records every stopped control falls below 88.59% on an independent upper test.

[Design before acquisition](DESIGN.md) · [Delayed control](CONTROL.md) · [Signed source and detector](acquire.py) · [Every contact](trials.json) · [Second calculation](check.py) · [Results](result.json) · [Tests](test_visit.py) · [Lean](Visit.lean)

## What the observers do

Take the component containing observer 0 in each of the four complete archived spheres. Every pair of enrolled neighbours takes a turn on fresh copies. Both orientations count. One holds a double and the other a vacancy. The first three other participating owners by archive index each hold a colour. All remaining loads are neutral singles. This balances the charge for the stationary gradient. The answer holds for any compatible stationary gradient. The transverse preparation is the declared vacuum.

The two holders let a strict pair form coherently with its collar private. One record later they exchange their stocks in full through the same contact. One record after that they apply the adjoint of the writer. They record blank, two singles with charge on its original side, or two singles with charge on the opposite side. **Only two singles with charge on its original side give the launch flag.** At this point the two possible paths have returned the link translation, the charge reports agree and no further source acts. A copy that failed stays in the preparation denominator. A second copy is needed for a different terminal measurement.

In one history the charge crosses before the first wait and comes back in the exchange. In the other it crosses in the exchange and comes back at the final reading. Each spends exactly one comparison on each side. The phase from the stationary electrical price cancels. Both histories are necessary for the cancellation of the vacuum contribution. A private record distinguishing them leaves at most 2.51% in the specified one-quantum packet on the successful outcome. Omitting the exchange gives one-quantum probabilities between 58.51% and 98.84% on the radiating contacts, counting any direction. These are different control preparations.

## What the receivers record

At release and after counts 1, 13, 150, 151 and 1024 on the matched c3 schedule, compare all-mode splitter clicks with a second bank sorting the predicted packet from the rest. The sorter uses the difference between the two separately calibrated current histories. Both banks have the same orientation-independent answers at every wait by the free-step identity. The [receipt](trials.json) therefore stores each result once. Total-number conservation alone cannot determine whether the direction agrees.

| Level | All contacts | Capable of launch | Mean flag rate | Lowest detector bound on a flag |
| --- | ---: | ---: | ---: | ---: |
| 1 | 105 | 101 | 0.15635% | 95.804% |
| 2 | 409 | 383 | 0.13842% | 95.828% |
| 3 | 1,671 | 1,595 | 0.14451% | 95.819% |
| 4 | 6,789 | 6,526 | 0.15350% | 95.806% |

Of the 302 contacts with an actual strict write on the archived primary service, 290 can launch on the new apparatus. Including all 12 bridges, this group gives 0.14910% mean flag rate and a conditional bound above 95.86%. The archive supplies the complete component and strict labels. The new emitters and measurements are simulated. The mean weights each tested contact equally. It gives no abundance in a larger sphere.

The worst matched one-packet probability is 95.9090%. Omitting the first free step still gives more than 94.40% on all launching contacts. Freezing the field entirely while the receiver advances its template leaves the same photon count. At count 13 its best packet match is 81.852% rounded up, at 150 it is below 56.0%, at 151 below 55.7% and at 1024 below 48.7%. None passes 94% at those four counts. A mismatched clock could also cause this rejection. We corrected a factor of two in the independent comparison angle by matching the one-record control before reading longer waits.

## Scope and replay

The [official row](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4) asks about persistence. The numerical benchmark is an internal check. The charge and its neutral partner supply the two alternatives of a single strict pair. The partner alone supplies no launch. The equal durations are the shortest positive equal visits on the declared clock. All eligible contacts and both directions enter. Their opposing signed histories give the same probabilities by reversal. The bound does not choose a layout for survival. The apparatus, schedule, vacuum, action unit and complete calibrated detectors are supplied. This is additional evidence for the prepared quantum, with the expected partial mark unchanged.

Use Python with NumPy and SciPy from the repository root. Omit the mounted option to replay from the pinned copies. The [source register](../../../runs/manifest.json) identifies the seed 2026120113 and release 20261203-electric-seams-v1. [Results](result.json) give all four mounted manifest SHA-256 values. Each trial row starts with the owners and orientation of the native strict service (+1 for double first, −1 second, 0 absent). Remaining probabilities are rounded to units of 10⁻¹². On bridges the conditional columns for an impossible flag are zero placeholders. The omitted-exchange arm has its own flags. Its one-count entries refer to any single mode collectively, without a packet constraint.

```sh
module=model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit
python3 -B -m "$module.acquire" --mounted
python3 -B -m "$module.check"
python3 -B -m pytest -q --import-mode=importlib -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_04/equal_visit
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_04/equal_visit/Visit.lean)
```

## Does the strength change with frequency?

On the three archived Level 1 strict contacts use another detector, resolving each of the 26 frequencies. This exploratory extension was chosen after the aggregate results. For each line count a stay flag with one quantum there and none anywhere else. On other copies ask for two on that line and none elsewhere. Measure the first sharp flux kick on separate charge copies. Its squared projection on this line is u². With θ the phase per record and ω = 3 sin θ, two equal visits give

    P₂/P₁ = sᵢ(1 + cos θ),
    2ω P₂ / [3 u²(1 + cos θ) P₁] = 1/54.

Indeed aᵢ = exp(−iθ)bᵢ, so the ratio is |aᵢ+bᵢ|²/2. The common success and vacuum factors cancel. Here 1/54 is the declared h/κ scale in the specified probe convention. The [number calculation](lines.py) uses the two complex amplitudes and the [tests](test_visit.py) reconstruct the counts from the squared kick and measured frequency. All 78 model comparisons agree to within 2 × 10⁻¹⁷ in this calculation. A planted change of the coherent amplitudes by √(1+k/(9+k)) at fixed reference kick returns the corresponding factor 1+k/(9+k) on every line.

The [probabilities](lines.json) are per attempted source. For the two-count event they range from 1.32 × 10⁻¹⁶ to 2.27 × 10⁻⁶. A finite bank may leave weak lines entirely unresolved. The sharp kick and counts are separate calculated readings under shared model assumptions. This instrument has no intrinsic onset to report on these lines. Compare the different timing responses of the [electric price](../../row_23/free_crossing/README.md) and [full work](../../row_23/free_crossing/WORK.md).
