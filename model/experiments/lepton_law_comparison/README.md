# Opposite launch phases distinguish the two native position laws

Two simulated stations read a marker at every port of the same isolated 12-port echosahedron. They prepare equal two-port launches with opposite quarter-turn phases and independently calibrate each law on the same localized home-return probability. At port 1, the Interval Echo reading changes by **24.28 to 37.81 percentage points** across the four paired stops. The pooled Mamenas–Visser position law gives exactly zero. Copying the launch location removes the phase contrast in both laws. No lepton masses enter the apparatus or the comparison. [Protocol and controls](PROTOCOL.md) · [Complete detector banks](results.json)

| Mamenas–Visser offers | Matched probability of localized home return | Interval Echo exchange time | Interval Echo difference at port 1 | Mamenas–Visser difference at port 1 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.916667 | 0.263472 | +0.242815 | 0 |
| 2 | 0.841667 | 0.370389 | +0.314781 | 0 |
| 4 | 0.713244 | 0.517654 | +0.374772 | 0 |
| 8 | 0.523544 | 0.715436 | +0.378111 | 0 |

The table gives the probabilities from the two finite laws. The measured difference subtracts the negative-phase port-1 frequency from the positive-phase frequency. Both independent count banks separate the laws at each stop. The smallest lower bound on the Interval Echo difference is 0.237927. The largest absolute deviation of any Mamenas–Visser difference from zero is 0.001212. Each entry uses 1,048,576 starts per station and arm. The 99% simultaneous radius for one bin is 0.002410, rounded up. Every bank includes all 12 possible terminal ports. [Acquisition code](./__main__.py)

## Finite implications for the terminal readout

In Interval Echo the declared one-load cell gives the free Hamiltonian \(H=48I+L/2\), with \(L\) the port Laplacian. The identity term gives a common phase. Write \(U(t)=\exp(-itL/2)\). Opposite quarter-turn launches at ports \(a,b\) change the receiver probability at port \(j\) by \(2\operatorname{Im}(U_{ja}\overline{U_{jb}})\). The localized calibration uses \(|U_{aa}|^2\) alone. Its spectral sum is monotonically decreasing between zero and \(\pi\) divided by the spectral width because the spectral weights are nonnegative and each difference of eigenvalues stays within one half-cycle. The first crossing therefore fixes the exchange time without the phase-arm data. A direct matrix exponential reproduces the spectral calculation. [Interval Echo one-load law](../../candidate_laws/interval_echo/SPEC.md)

In Mamenas–Visser the two sharp SWAP signs have projectors \((I\pm S_e)/2\). Every booked rotation preserves the two local sector projectors. For any terminal sector function \(f\), summing the two signs gives the Heisenberg effect \((f+S_e f S_e)/2\). Uniform offers on the complete native cell therefore give the marker kernel \(I-L/60\). A fixed offer word, or an offer schedule independent of intermediate records, preserves phase blindness for terminal sector reads. The implementation checks the full 36-dimensional endpoint Kraus effects on every seam. The largest residual is \(2.22\times10^{-16}\). [Finite SWAP branch theorem](../../candidate_laws/mamenas_visser/openwave/row_02/native_flight/README.md#what-complete-position-records-can-establish)

Both laws use the same port incidence, launch location probabilities, phase convention, terminal detector menu and localized-return calibration. Their preparations use a supplied coherent source with a separately read quadrature. Interval Echo evolves freely until the calibrated stop. Mamenas–Visser pools the native retained signs and uses offers independent of those signs. An experimental law decision requires identifying the same phase preparation, material marker and native service in a common observed apparatus. The opposite-phase probability separates those two specified transport processes. Assigning a charged-lepton identity to the marker requires calibrated mass and decay measurements on the same material.

Replay from the RER repository root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.experiments.lepton_law_comparison
```
