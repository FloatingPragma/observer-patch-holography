# Signed recoil on an open rail

Both simulated stations resolve opposite linear phase gradients on five ranged ports of each of the 18 archived donors. The posted and retained native arms keep the same complete position probabilities under either gradient and under zero kick. A supplied coherent guide produces signed travel and a separately resolvable energy increment on the same starting packets. The registered arms therefore lack the signed displacement needed by this mass reader, even with winding removed. The clock and recoil on the supplied guide establish sensitivity to the intended effect. [Protocol](DESIGN.md) · [Position, calibration, energy and clock records](records.json.gz)

| Compared records | Result |
| --- | ---: |
| Gradient standards at −π/4, 0 and +π/4 radians per edge | Within 0.00270 rad per edge |
| Native kick-arm displacement from the launch centre, both readers through offer 6 | Below 0.00845 edge |
| Either signed coherent control at local offer 2, both readers | Above 1.07280 edges |
| Mean energy increase of either kicked packet over zero kick on the supplied guide | 0.24264–0.25072 guide energy units |
| Largest clock-quadrature residual against a forecast from the separate energy counts | 0.001015 |

The position, phase and energy intervals include a simultaneous 99% bound over seeded draws from the finite instruments. The source-centre bound is relative to the symmetric launch. The stronger equality for the native arms comes from the finite position rule. The stations use a sector census and a separately calibrated site-coupled binary pointer. Ranging uses the earlier independent reciprocal challenge records for the surviving ports. One offer is a local clock count, and a distinct Ramsey standard supplies half a radian per offer. The guide clock forecast uses each observed energy bin weight and the corresponding reference phase. The supplied packet has a spread of energies even at zero kick. [Ring ranging and clock precedent](../common_recoil/README.md)

## Why the null extends beyond the counted stops

Let (d) be the probability vector returned by the one-mark location reader. On an offered edge (e), the two retained sign branches have opposite interference terms. Summing the branches gives ((d+S_e d)/2), where (S_e) exchanges the two locations of that edge. The sector-preserving local turns leave this identity intact. The archived full-stock calculations verify the reduction for both kick signs and all surviving contacts. The posted product service preserves the location word. Multiplying the prepared placement amplitudes by (exp(i q x)) for the calibrated gradient (q) leaves the initial (d) invariant. Composing either position map gives identical location probabilities for all finite stops of this instrument. Longer runs or finer spatial counting on this path cannot supply the missing recoil. [Signed-branch cancellation and finite recoil inference](../charged_recoil/ChargedRecoil.lean)

The finite mass-shell inference requires a physical momentum (p) and a nonzero energy increment (g) on the same identified Lorentz shell. It then fixes (m=(p^2-g^2)/(2g)) in natural units. The open rail measures a gradient in radians per edge and an energy difference for the supplied guide. A native phase-carrying transport and a shared physical four-momentum calibration remain open. No charged-lepton mass entered the preparation, calibration or readout. [Finite Lorentz mass shell](../../../../../../Lean/Geometry/MassShellKinematics.lean)

Read-only replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.linear_recoil.measure
```
