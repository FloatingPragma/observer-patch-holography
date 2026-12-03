# Position interference on the LDC lepton candidate

The LDC lists the lower weak stock on Level 202 footprint **4293383343** as its charged-lepton candidate. The birth record names source **1431127786** and partner **1431127797**. The defining arrival is the lower reading at **1431127787, port 1**. The experiment authenticates that receipt and follows the stock it selects. The earlier compact preparation at the source shared the birth but selected the stock before this receiving measurement. [LDC candidate table](https://ldc.floatingpragma.ai/standard-model.html#charged-leptons) · [Source identity and charge](../../row_02/defect_comparison/electron_decision/README.md)

The replay reproduces **57,605 accepted arrivals out of 4,194,304** strict births, after four exposures on the published 552-port guide. We use separate copies of that accepted arrival for the two comparisons below. The observers read the position of the lower stock at the terminal detector, and the receiver's own separate clock banks date the appointments. [Detector counts and clock clicks](lepton-candidate-readout.json) · [Executable replay](lepton_candidate.py)

## Let the received stock go again on the open guide

With all **1,437 seams** still open, the counts at the receiving port fall and recover. The supplied phase-erasure control preserves the energy weights and pools over their labels. It leaves the return probability constant at **7.62421%**. Both arms use 262,144 replicas of the accepted lower arrival per appointment.

| Elapsed on the receiver's fast hand | Return clicks, coherent | Return clicks, phase erased |
| ---: | ---: | ---: |
| 0.000 | 262,144 | 19,958 |
| 0.496 | 180,453 | 19,999 |
| 0.998 | 69,256 | 19,942 |
| 3.496 | 3,998 | 20,013 |
| 4.497 | 68,885 | 19,872 |
| 7.998 | 13,001 | 20,078 |

The return detector recombines contributions from 107 populated exchange energies in the numerical decomposition. On the same graph an exact integer calculation gives
$P''(0)=-3$, $P^{(4)}(0)=107/4$, and $P^{(6)}(0)=-5123/16$. Their combination $P''P^{(6)}-(P^{(4)})^2=245$ rules out a constant plus a single sinusoid. The direct propagation gives the same return probabilities as the sum of spectral cross terms. Erasing those terms explains the flat control.

## Isolate one frequency on the same delivered stock

The registered custody route takes the same lower arrival through 15 full swaps to the evacuated observer cell **1431127699, port 0**. We open its native seam to port 1 and replay the [matched phase-erasure test](REPAIR_INTERFERENCE.md). Independent contrast and exchange counts give sector energies 8 and 9 in this aperture. A half-transfer makes both arms give equal immediate position probabilities. A balanced parked or full-swap slot then changes the relative exchange phase.

Three observer-clock pulses after that slot, the parked arm gave **0 of 262,144** home clicks and the swap arm gave **262,144 of 262,144**. Pooling both gives **262,144 of 524,288**. At nine pulses the arms reverse and the pool again gives exactly one half. The arrival detector and local clocks give 1.00140 rad per exchange-time unit, with a 99% interval [0.98524, 1.01756] under the clock calibration. The independent one-unit energy difference predicts that rate in the declared units. The same one-gap interference mechanism works on the listed lepton candidate. The single line belongs to the isolated seam. The open guide's departures and revivals carry multiple gaps. These are material-detector positions, and the candidate's [relativistic rest-energy tests](../../row_02/defect_comparison/electron_decision/rest_readout/README.md) remain the relevant comparison to OpenWave's mass-frequency criterion.

The [field-to-phase follow-up](FIELD_FEEDBACK.md) uses the same received stock to test whether electric flux can account for the clocked phase rate.

## Replay

From RER with the sibling LDC checkout available:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.lepton_candidate
```

Add `--material /path/to/l202 --cache /path/to/catalogue-cache` to verify the original lower receipt from the archive and public catalogue before acquisition. The two flags may point to the same cache.
