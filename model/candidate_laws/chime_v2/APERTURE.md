# How much of the clock reading comes from the spatial filter?

**2a and 2b.** The [relay records](PULSES.md) show an actual triggered reply in the simulation. Their elapsed times use a second measurement on a separate copy. The filter applied to that copy changes the inferred duration substantially. This is an exploratory reanalysis of the same data, with no new launches.

## One sender, three ways to count

Sender 582 launches a signed impulse. Its relay replies at the first threshold crossing. The sender identifies the return against a passive copy. All 256 trips match, with trigger and return delays of 5 and 10 counts or 8 and 16 counts. No passive comparison fires. The clock uses the measured endpoints. Neither the logarithmic ratio nor the finite prediction in this comparison predicts which count first crosses the threshold.

On the separate timer copy the signed filter combines **79 corners out to five hops**, including the addresses of both relays. Its weights sum to one, with negative terms summing to −0.14355. The relay replies occur on the active copy only. The filter, informed by the finite response pilot, uses neighbouring reports delivered for later analysis.

Hold the recorded endpoints, pulse signs, baseline subtraction and trapezoid integration fixed. In the two counterfactual columns use only the sender or replace each weight by its absolute value and normalize to unit sum. Each entry divides the mean integral at the earlier launch by the mean at the later launch.

| Relay | Launch counts | Signed filter | Sender alone | Absolute weights |
| --- | --- | ---: | ---: | ---: |
| 102 | 14, 24 | 1.545 | 1.844 | 1.443 |
| 1245 | 14, 24 | 1.491 | 2.010 | 1.422 |
| 224 | 15, 22 | 1.353 | −0.746 | 1.350 |
| 1782 | 15, 22 | 1.334 | 11.668 | 1.327 |

The sender alone has 672 and 800 nonpositive increments out of 1,664 in each run. On the repeat, 35 of 128 whole intervals are nonpositive. Those ratios describe a failed clock. Both spatial filters have positive increments throughout the measured flights. Monotonicity alone leaves different rates possible. The data support the signed filter on these trials. They leave the choice of a physical time standard open.

## How independent is the strip check?

The [strip reader](pulse_read.py) uses disjoint trials for travel and amplitude. But both final estimates of q use the central amplitude series. The travel calculation integrates it in units fixed by the mean of t times that amplitude over counts 16–32, a calibration motivated by inverse-delay decay. The rate calculation uses the amplitude at 26. The shared measurement matters when assessing independence.

Estimate the rate from the first 16 pairs and the travel prediction entirely from the other 16. For baselines of 2, 4 and 6 rows the differences are −0.00067, +0.02239 and −0.03440. Reversing the halves gives +0.00002, +0.02521 and −0.02870. Separate data preserve the two larger misses. The split retains the calibration convention.

[Code](aperture_control.py) · [Values, standard errors of the integrals and input hashes](aperture_control.json). Run `.venv/bin/python -m model.candidate_laws.chime_v2.aperture_control` at the repository root. Add `--write` to replace the saved analysis.
