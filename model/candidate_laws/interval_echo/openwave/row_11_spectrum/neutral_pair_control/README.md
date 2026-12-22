# A neutral-pair arrival control on the settled level-202 chamber

Both simulated observers read a vacancy and an excess in the same remote owner on a single event. At four exchange units they record **3,182** and **3,067** joint arrivals, respectively, in **268,435,456** starts per station. The calculated probability is \(1.1546893\times10^{-5}\). The source-off and parked-exit controls both give zero. [All four terminal outcomes, confidence intervals and replay](records.json) · [Acquisition](measure.py)

The source takes the first live outward gateway of owner 0 in the reciprocal level-202 strict clock component. The vacancy starts on that gateway's local port 1. The excess starts at its first live internal neighbor, port 0. The host is independently prepared with one unit elsewhere. Written seams retain their recorded addresses and are prepared in the parked zero-contrast arm of the settled-chamber experiment. The live gateway connects to owner 3, port 2. The terminal read checks both signs of the load deviation on all twelve receiver ports, distinguishing neither, vacancy only, excess only and both. A two-sign receipt implies zero net charge in that receiver and accounts for the entire prepared pair. [Chamber closures, reference and native seam check](../settled_pair_search/README.md)

| Exchange time | Probability of both readings | Station A | Station B |
| ---: | ---: | ---: | ---: |
| 1/4 | \(1.5652\times10^{-10}\) | 0 | 0 |
| 1/2 | \(6.6008\times10^{-10}\) | 0 | 0 |
| 1 | \(2.5254\times10^{-9}\) | 1 | 1 |
| 2 | \(9.4693\times10^{-8}\) | 19 | 25 |
| 4 | \(1.1547\times10^{-5}\) | 3,182 | 3,067 |

The initial signal is small even with an address and sector known in advance. The finite recurrence finds that the first joint arrival needs four exchanges. There are four distinct terminal words at that distance and two shortest paths to each. The exchange amplitude is \(-1/2\), so the summed probability starts as \(t^8/9216+O(t^{10})\). There is no cancellation between equal-length shortest paths. The finite-time calculation uses every ordered word in the complete 32,220-word invariant sector. A centered fixed-step Taylor evolution independently agrees with the exponential multiplication to \(8.41\times10^{-14}\) in vector norm. Its analytical series truncation term is below \(1.53\times10^{-23}\), with floating-point disagreement reported separately. The saved intervals account for count sampling at the registered stops.

Parking both live exits of owner 0 leaves the same pair preparation inside and exactly blocks the two remote load deviations. With the source off, the filled host has neither defect. The distant counts therefore test delivery and the two independently signed load reads. The source supplies the pair. Its propagation does not establish a bound state, a neutral species identity or emission by a decaying particle. [Complementary five-defect two-receiver support check](../wide_ejecta_support/README.md)

From the RER root:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=../oph-model-sim:. \
  ../oph-model-sim/.venv/bin/python -B -W error \
  -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.neutral_pair_control.measure
```
