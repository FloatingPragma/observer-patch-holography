# Surface measurements from settled Loom journals

**2a · Observer measurements.** The eight largest-scale central
circulations have a driven field description on two angular coordinates
and a write index. A [quantum version](QUANTUM_SURFACE.md) fits this
limited set of comparisons with a stated error. The data discriminate
the nonlinear drive. They leave the quantum action unresolved.

**1 · Repair and 2b · Agreement.** No new simulation or intervention.
Use these [eight random settlements](manifest.json) with 80 or 320
homes. Home 0 and home 79 or 319 agree on the active deliveries.
Count a seam once. The local origin write labels the measurement.
An observer needs the delivered prefixes to do this analysis. The
angular chart, orientation and \(h=1/3\) per write are conventions.
A common elapsed time or SI length has yet to be calibrated.

[Plan](SURFACE_PLAN.md) · [All writes](surface.py) · [Results](surface.json)
· [Withheld measurements](surface_forecast.py) · [Scores](surface_forecast.json)
· [Tests](test_surface.py) · [Plots](plot_surface.py)

## What a receiver can see

On L2-7093, compare the eight closing coefficients in every one of
the first 24 writes. The second row uses opening contrasts, ordinary
transfers and Loom's [calibrated nonlinear response](READER.md).
All electric averages, closings, loop values and sign outcomes are
withheld from this prediction. Home 0 can perform it after exchange.
Each map shows the same eight real harmonics weighted by the mean
coefficients over the indicated writes. The angles show a supplied
orientation and the colour shows signed stream amplitude.

![Three eight-write averages of measured and independently predicted transverse coefficients](loom_forecast.svg)

These 192 measurements give \(\chi^2=198.0\) with nominal upper tail
0.369 for the classical conditional means and detector variance. The
[quantum calculation](QUANTUM_SURFACE.md) uses the same means and
includes its own disturbance and covariance. These are retrospective
tests on previously collected histories.

## Which two-dimensional field?

Take the oriented edge by corner incidence C from the
[recorded rings](sweep.py). Put \(M_{aa}=\deg(a)/6\). Solve
\[
 C^TC V=M V k^2,\qquad V^T M V=I,\qquad P=CV k^{-1}.
\]
Here k is diagonal and positive. The constant mode has no circulation.
Use the lowest three and next five modes. P has orthonormal columns in
the kernel of home divergence. The [round chart](../../archived_laws/unison/round_screen/geometry.py)
uses only the mesh. Align each full multiplet to the sampled real
spherical harmonics by an orthogonal change of basis. The smallest
principal cosine for either subspace exceeds 0.999 on both layouts.
This is a check of the dictionary before any detector report.

| Layout | Dipole k | Quadrupole k | Quadrupole from dipole × √3 |
|---|---:|---:|---:|
| 80 homes | 1.0101 | 1.6707 | 1.7495 |
| 320 homes | 0.5175 | 0.8850 | 0.8963 |

Thus the coefficients define a smooth scalar stream display by summing
the eight real harmonics on the sphere. The corresponding transverse
basis for a vector field uses the quarter-turned angular gradients
divided by \(\sqrt{\ell(\ell+1)}\). Neither display measures a third
spatial coordinate. These two levels alone cannot prove convergence.
The paper's full refinement concerns the polyhedral screen.

## Test without following any link trajectory

Project the central seam closing onto P to get y. Project the lower
endpoint's gains onto P to get J, verifying the opposite gains.
Coherently orient each complex loop report. Project
\((2\Im b_3-3\Im b_2)/5\) onto V by ordinary transpose to get G.
Let g be its conditional mean. [Electric balance](BALANCE.md)
gives, component by component,
\[
 p_0=0,\qquad p_{t+1}=p_t+J_t-h k g_t,\qquad E y_t=p_{t+1}.
\]
This is the transverse impulse equation. At this stage the magnetic
response g can be arbitrary. The conditional measurement variances
are \(1/s\) for y and \(\alpha/s\) for G, with
\(\alpha=(13/25)(V^T V)_{jj}\) and \(s=1/3\). The latter Gram
matrix is diagonal on these multiplets, checked numerically. Using
unit weight in place of the squared column length would miscount
noise at the degree-five corners.

Let L be the lower triangular matrix of ones, including its diagonal.
Compare y with \(LJ+AG,\ A=-hkL\). The residual has covariance
\((I+\alpha AA^T)/s\), including shared earlier reports. All tests
below whiten the whole time series for each mode. The raw loop
forecast accumulates substantial noise, visible on the full 87-write
example. A good joint score can coexist with poor point predictions.

![Long record showing uncertainty of the accumulated measured loop prediction](loom_surface.svg)

| Conditional test | L1 χ², 464 readings | L2 χ², 2,896 readings | L2 without longest, 1,576 |
|---|---:|---:|---:|
| Projected balance | 431.8 | 2,894.7 | 1,663.6 |
| Round k from the dipole | 431.9 | 2,894.7 | 1,663.8 |
| Same k on both bands | 444.1 | 2,938.5 | 1,683.4 |
| Omit J | 476.7 | 3,052.4 | 1,768.0 |
| Omit loop force | 755.1 | 6,237.9 | 3,054.2 |
| Reverse loop force | 773.2 | 3,706.8 | 2,093.5 |
| Linear waves driven only by J | 759.5 | 6,071.2 | 3,154.5 |

On L2 the projected balance has upper tail 0.503, falling to 0.061
without L2-6093. The total alone is insensitive to using the same k
on both bands. For a more specific test write R for the residual and
\(W=G+\alpha A^T(I+\alpha AA^T)^{-1}R\). Under the tested law, W
and R are independent conditional on the signal because their joint
Gaussian errors have zero cross covariance. Project the whitened R
onto whitened \(-h k_{\rm native} L W\) and divide by the length
of that direction. This gives a standard normal contrast under that
law. In the L2 quadrupole it is 5.41 for equal k, 0.20 for native
and 0.08 for round. Without L2-6093 the values are 3.84, −0.45 and
−0.55. The round and native formulas remain indistinguishable here.

The last row uses no G. Initialize X from the first signed seam
contrasts projected by P, use \(g=kX\) and advance \(X'=X+hp'\).
The only uncertainty in this deterministic hypothesis is in the
closing readings. Its failure motivates the independent
[nonlinear source and quantum tests](QUANTUM_SURFACE.md).
