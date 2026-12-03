# A two-baseline release test on the Level 202 electric lead

On the real six-station loop of footprint **4290827250**, a localized electric tag changes the readings at all three receivers **when a mobile lower weak stock is present**. On the upper-filled reference with that stock removed, every signed drive leaves the zero-lower-stock sector unchanged. Neither this test nor the original native booking supplies a clocked carrier-free arrival. An independent geometric test on the same six stations also fails to fix the far range, even if we grant equal physical seam lengths and identify the local port angles with physical bearings. [Replay and instrument readouts](flight-baseline-test.json) · [Original native book](NATIVE_FLIGHT_TIMING.md)

## Release and positive control

We authenticated all 24 guide edges against the model's internal cell seams or the archived reciprocal Level 202 enrollment and native mouth labels. Only two ports in the source cell `1430275750` are populated in the one-lower-stock preparation, with the two arms of the same coherent launch on ports 6 and 8. Port 8 receives an idle, positive or negative electric quarter turn. The registered material exchange is run identically in each arm. Receiver detectors read the local lower-stock probability at 49 driven exposures. An independent spectral solution of the exchange equation checks every output of the released Wasm engine. This is a prepared guide comparison, not a newly identified proper-time readout.

| Receiver | Enrolled seams from source along test leg | Largest difference in lower-stock probability between the two signed turns |
| --- | ---: | ---: |
| `1430275929`, port 10 | 1 | 0.44385 |
| `1430275934`, port 0 | 2 | 0.23601 |
| `1430275922`, port 1 | 3 | 0.18598 |

All detectors are empty at launch. At the far receiver the first sampled contrast above 0.001 is at 6.75 exposures, versus 9.00 at a threshold of 0.05. These are detector-threshold crossings of the same material response, not timestamps of a common causal front. The time axis is the driven exposure. When the lower stock is removed, each link exchange fixes the all-upper reference and the electric turn acts as identity. This follows edge by edge from the native swap and charge matrices in the zero-lower-stock sector. No receiver of that preparation can distinguish a source tag, so there is nothing to reflect or timestamp on this mechanism. This does not rule out other preparations or a different propagating field sector. [One-stock sector and local charge drive](CARRIER_SIDEBANDS.md)

## An independent challenge for the distance reader

The six checked pairs of incident native mouths have slow-response cosine \(-1/\sqrt5\), i.e. an angle of \(116.565°\). To give this ruler its best chance, let that really be a measured physical angle at each station, and grant all six static seams equal physical length, set equal to one for convenience. This step uses no pulse timing. The chord at two hops would then be \(\sqrt{2+2/\sqrt5}\approx 1.70130\), not two. The opposite station at three hops is still ambiguous. These are two explicit Euclidean placements of the **same loop**, with all the same edge lengths and local loop angles.

| Placement | Near and middle distances | Far distance | Twist comparison around the middle seam |
| --- | --- | ---: | ---: |
| Alternating-height six-cycle | 1, 1.70130 | 1.97343 | 144° |
| Folded six-cycle | 1, 1.70130 | 1.89443 | 180° |

This is an identifiability test of the selected **local** survey readings, not a fit to all possible observations of the Level 202 reconstruction. The booked Level 202 terminal charts at these six stations connect to two *off-loop* receivers. None is a comparison that measures the missing twist on the loop. To break the specific ambiguity, observers can independently compare the first and third leg directions projected normal to the middle seam, or triangulate the far station using calibrated relative frames. If \(d=1/\sqrt5\) is the dot product of consecutive forward unit legs and \(\phi\) is the projected angle, the far squared chord on this hypothesis is \(3+4d+2[d^2+(1-d^2)\cos\phi]\). A withheld direct bearing or chord should predict a different reading for the two shapes. The station distances remain uncalibrated in the native volume until such a comparison is available. [What native port rank and causal order measure](../../spacetime/README.md) · [Operational echo and rest tests](../../spacetime/RADAR_STATIONARITY.md)

Movement in the reconstructed volume would be a difference between physical positions assigned to **the same tag** at successive clocked events. For a relativistic result, independent moving observers should predict one another's position, time and transported-clock readings on withheld events. A raw gateway step, a journal update or a guide phase displacement has no such interpretation by itself. The next flight appointment should give a blind, carrier-free arrival on the same independently surveyed baselines, and a phase-aware transverse and longitudinal comparison on that same arrival. [Parallel helicity discriminator](TRANSVERSE_HELICITY.md)

From the RER root, use the Level 202 material folder, its native `ports.u8`, and the LDC checkout.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.flight_baseline_test "$MATERIAL" "$PORTS" "$LDC/docs/LSS" --verify
```
