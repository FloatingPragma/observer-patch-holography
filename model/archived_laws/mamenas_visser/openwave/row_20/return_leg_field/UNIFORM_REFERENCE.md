# Absolute voltage from the home observer’s return clock

The directed return times predict the original voltage at every measured shell, including both single-cell source placements. The existing field meter uses a marker launched at the source and a reference marker launched from a uniform choice of registered addresses. That same reference fixes the voltage zero on each finite board. No shell determines a fit parameter. [Source-centered voltage intervals and timing forecasts](uniform_reference.json) · [Independent field meter and its raw counts](../comparison_green/results.json)

Write \(H(y)\) for the number of home offers expected before the first arrival of a marker launched at \(y\). For a source of degree \(d_s\) on a board of \(N\) ports, let \(\bar H\) be its mean over all starting ports. The grounded hitting theorem and the mean-zero convention give \(V(y)=[\bar H-H(y)]/(2d_sN)\). For the actual detector exposure of \(T\) global offers, the registered voltage is

\[
V_T(y)=[(P^T H)(y)-H(y)]/(2d_sN).
\]

Here \(P^T\) means \(T\) updates of the measured single-marker transition. Equivalently, draw a second start from the marker distribution after \(T\) offers beginning at \(y\), and compare its expected time home with that of the immediate launch. The difference has no arbitrary zero. The code independently solves the home-counter first-step equation, applies the actual finite exposure, and averages uniformly over the receiver addresses of each original bank. For the antipodal cell source the receivers are grouped around port 3. At a one-offer exposure the calculated response reduces to the known source-minus-uniform injection divided by twice the matching-menu size. [Finite theorem](ReturnLeg.lean) · [Stopping-time calculation](uniform_reference.py) · [One-offer source and normalization checks](test_uniform_reference.py)

| Board, source port | Shells including the source | Clock and sharp-sector intervals containing each full forecast | Predicted outermost voltage |
| --- | ---: | ---: | ---: |
| Cell, 0 | 4 | 16/16 | −0.055556 |
| Cell, 3 | 4 | 16/16 | −0.055556 |
| 20 cells, 0 | 15 | 60/60 | −0.183213 |
| 80 cells, 0 | 33 | 132/132 | −0.198654 |
| 320 cells, 0 | 65 | 260/260 | −0.202351 |

Each radius contributes two detector readings in each of two simulated laboratories. The simultaneous 99% binomial intervals propagate the measured clock gain from the source-centering audit. The conservative numerical allowance covers the grounded solve, transition iteration, shell averaging and reporting precision. Its largest value is \(4.08\times10^{-9}\). This is a retrospective same-source test using previously acquired field counts. The unrestricted means are predictions of the finite hitting-time equation. The separate launch experiment supplies actual arrival and timeout records at specified cutoffs. [All numerical allowances and comparisons](uniform_reference.json) · [Reconstructed detector intervals](../far_field_audit/README.md) · [Direct timer observations](TRAJECTORIES.md)
