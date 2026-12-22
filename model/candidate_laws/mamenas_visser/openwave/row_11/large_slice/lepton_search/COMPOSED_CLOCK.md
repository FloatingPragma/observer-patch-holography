# A two-contact composed clock on the held level-202 path

The clock built from the full chronological pair of commanded turns leaves a positive energy deficit for each of the 32 possible falling-charge, two-new-collector assignments. The smallest simultaneous lower bound from two simulated stations is **0.585403 radians per word** with aligned ground readings and **0.729778** with signed phase origins. Retained comparisons produce many joint line changes. Parking both turns preserves this result at almost the same rate. This control shows that reading after moving a stock between two different local analyzers can give an apparent decay. [Station counts and clock checks](composed_clock.json) · [Independent single-contact experiment](README.md)

## Reference word and observer checks

The sealed gateway-to-internal path uses the actual source port 10, its reciprocal port 8, and the adjacent port 3. The held turn settings come from the recorded four-negative banks. Replay reproduces the original donor's 96 detector bits before a fresh rung measurement selects the charged input. The two clear stocks start at their local ground readings.

Let \(U\) be the certified gateway's endpoint turn and \(V\) the subsequent internal endpoint turn. The commanded word on the three sites is \(U\otimes(VU)\otimes V\). The central clock tests the chronological product of both turns on a shared port. Reversing the order changes the middle analyzer while preserving its phase spectrum, since \(UV\) and \(VU\) are unitarily conjugate. The two stations independently read the lowest adjacent phase interval in each site and sector with \(2^{32}\) simulated draws per quadrature. The signed spectrum lies away from the phase wrap for all three simultaneous site readings.

| Site | Clear adjacent gap in radians per word | Marked adjacent gap in radians per word |
| --- | ---: | ---: |
| Source gateway port | 0.675116 | 0.484861 |
| Reciprocal gateway port | 1.112921 | 0.778292 |
| Adjacent internal port | 0.880437 | 0.336297 |

In the signed readout each ruler reports \((-g,0,+g)\); in the aligned ground comparison the lowest line is assigned zero. Every eligible comparison uses a transferred mark with a measured decrease of charged energy, two individually positive clear rungs, and the source and receiver ground references of that convention. The energy deficit is the sum of the final calibrated readings minus the sum of the initial calibrated readings. A work-free event requires zero deficit. A joint event with the required directions and a deficit interval enclosing zero would preserve that candidate. [Energy balance implication](../../two_collector_work/TwoCollectorWork.lean)

| Same prepared parent and analyzers | Joint line changes with aligned grounds | Joint line changes with signed origins |
| --- | ---: | ---: |
| Both retained comparisons, turns follow minus | 112,772 | 47,556 |
| Both retained comparisons, turns parked | 112,160 | 47,880 |
| Commanded word with no comparison projectors | 0 | 0 |

The observed event bins retain both sign choices and the independent count of preparation refusals. The work requirement follows from the separately calibrated energy intervals on both conventions. The commanded-word control recovers the original rungs exactly for each enrolled eigen-preparation.

## A retained sign word has its own repeat record

The four chronological sign operators act on the complete 81-dimensional one-mark space. The executable checks their joint completeness. For each word with a minus sign, the largest numerically computed probability of 16 successive admissions, over all one-mark inputs, is below \(4.216\times10^{-4}\). The two-minus spectral radius is 0.757929. In the two-plus arm, both orthogonal projections must fix a state for it to retain norm and have a unit-modulus eigenvalue. That branch returns the state at phase zero. The two-turn commanded calibration and the retained instrument thus have distinct comparison records. A collective clock with separately identified emissions and receipts requires its own measured spectral and energy premises.

## Replay

Use the same two pilot archives as in the [single-contact experiment](README.md). From the RER checkout:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.composed_clock \
  "$WORK/pilot.records.npz" "$WORK/pilot.topology.npz"
```
