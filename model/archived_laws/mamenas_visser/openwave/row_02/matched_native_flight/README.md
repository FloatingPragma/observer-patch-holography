# Matched native flight gives a translation phase and an orbital clock

On the same two aligned level-202 releases, the selected continuation moves the mark one circuit port and preserves its winding. The temporal phase changes sign with the winding after removing the standing orbital advance. The parity-even gap is zero in the finite selected word and is bounded within **±0.00635 radians per period** by the simulated receiver counts. A supplied positive even-phase control resolves a gap on the same tape. [Protocol](DESIGN.md) · [Original-start records](records.json.gz)

## The two ranges and their appointments

| Release | Five-port circuit | Seven-port circuit |
| --- | --- | --- |
| 10 → 0 → 7 | 0, 7, 6, 2, 11 | 0, 7, 1, 5, 4, 2, 11 |
| 10 → 0 → 1 | 0, 1, 9, 4, 11 | 0, 1, 5, 4, 2, 6, 7 |

The replay checks all 24,000 archived center detector bits and uses the recorded stops 48, 500 and 1,000. The independent echo supplies 98,253 authenticated returns, 51 erasures and zero wrong replies on the scheduled links. Every completed round trip takes two ticks, setting the arc lengths to five and seven half-return ticks. The spatial reference reads one-step phases \(p=0,\pm2\pi/N,\pm4\pi/N\) on a circuit of length \(N\). No conversion to a physical momentum in SI enters the comparison. [Original ranged release](../ranged_release/README.md) · [Keyed echo instrument](../../row_20/independent_rod/README.md)

A period comprises \(N-1\) sequential exchanges, with the two directions booking the same edges in opposite orders. The endpoint of a localized probe moves by one port in either direction. The wrap is implemented by the full chain of exchanges. For each offer the clear standards are supplied and orthogonal, and the joint exchange flag stays blind to the mark's address. The calculation checks this on vacuum and on all six one-mark input lines of each scheduled pair. The two correct-sign outcomes split equally between stay and exchange, conditional on the sign. On a selected-minus exchange, the mark retains its actual booked rotation. After qualifying the orbital line, all five windings share the same law for the first refusal and the completed tape. The completion probability after \(r\) periods is \(4^{-r(N-1)}\), conditional on that preparation.

Each clock bank retains each of the two source signs, the measured source line, the aperture and line refusals, and the first failed appointment if any. The two separately seeded stations draw \(2^{48}\) model original starts per setting. At two periods the seven-port banks retain more than 2.1 million completed reads even in their smallest X bank. The sign pointer borrows one independently clocked quantum on a minus, copies that sign and recovers the quantum. The deposited records retain the number of such exchanges and the restored store word. The clear-standard actuator and the coherent loading frame have their own work, which the pointer balance does not measure. [Separate switch and reset comparison](../released_energy_receiver/README.md#separate-switch-and-reset-records)

## What the spatial and clock records imply together

On the admitted span, a period moves the mark and applies a calibrated orbital rotation \(R_x\) that depends on its input port. After a full circuit the product of those rotations is measured against an independent orbital reference. A real frame at successive ports transports that rotation so that \(G_{x+d}^{-1}R_xG_x=C\), with \(d=\pm1\) and \(C^N\) equal to the full circuit rotation. The selected standing line has a nonzero orbital phase of magnitude **0.110–0.442 radians per period**, calibrated from the full orbit and checked by the standing clock. In the stated frame, a mode with spatial phase increment \(p\) differs from the standing return by \(e^{-idp}\) per period. The signed angular bins of the material and its support are opposite on each admitted winding, with no wrap in the tested domain.

If \(Z_r(p)\) denotes the complex comparison after \(r\) periods, the independently measured translation factors at \(p\) and \(-p\) multiply to one. Therefore \(Z_r(p)Z_r(-p)=Z_r(0)^2\). This is an algebraic identity on the matched transport, even when the standing orbital phase is nonzero. The observer computes the parity-even gap using the principal phase of \(Z_r(p)Z_r(-p)\overline{Z_r(0)}^{\,2}\), divided by \(-2r\). The individual winding-to-standing comparisons independently resolve the signed translation phase. The table encloses the simultaneous 99% intervals across both release routes, both directions, the held epochs and one and two periods. [Finite opposed-return identity](MatchedEven.lean) · [Clock and count acquisition](measure.py)

| Range | Winding magnitude | Native selected even gap | Supplied even-phase control |
| --- | ---: | ---: | ---: |
| 5 half-return ticks | 1 | [−0.000368, 0.000356] | [0.13781, 0.13857] |
| 5 half-return ticks | 2 | [−0.000372, 0.000372] | [0.36142, 0.36217] |
| 7 half-return ticks | 1 | [−0.00599, 0.00607] | [0.06899, 0.08139] |
| 7 half-return ticks | 2 | [−0.00607, 0.00635] | [0.23840, 0.25070] |

These are radians per period in the principal residual band. The comparison establishes a phase-preserving selected continuation with a separate orbital advance and a signed translation phase. The selected branches permute ports and rotate each carried orbital. They supply no nonzero parity-even free gap in the tested band. The [direction-mixing comparison](../direction_mixing/README.md) follows this test with a fixed native booking word and a supplied two-order controller. Physical free energy and its native actuator work remain open.

## Replay

Run from the repository root with the authenticated center export and certified pilot topology.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.matched_native_flight.measure \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/matched_native_flight/MatchedEven.lean)
~~~
