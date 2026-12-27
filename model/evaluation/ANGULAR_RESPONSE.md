# Can angular smoothing rescue the independent packet counts?

**A positive circular average confined to one degree cannot close the first two bands** under the assumptions below. The smallest allowed second-to-first power ratio is above 1.291 for the extrapolated Level 202 input. The comparison ratio is .900. A constant gain cancels. This is a constraint on a proposed reader, independent of the Janus experiments. The final law remains open.

[Exact checks](test_angular_aperture.py) · [Input table](https://github.com/muellerberndt/universes/blob/ae03ee8ffcfdbf895705164a64217ed59adc9429/data/foreground_tests.js) · [Planck lensing analysis, Table 1](https://arxiv.org/pdf/1807.06210#page=11)

## 2a · What the reader would need to measure

Fix two angular bands of the same observer's lens reconstruction, multipoles 8–40 and 41–84. Use the first to set the overall power. The comparison is to the minimum-variance lens reconstruction recorded in the input table, with its own estimator and reference assumptions. Raw detector temperatures alone do not supply these powers.

In the table, one independent exchange per side with equal packet weights and one lens response gives a second-to-first ratio of 4.8624 on the complete Level 8 count survey. Level 202 gives 4.6840 as an analytic ensemble extrapolation from a local survey of 76 homes. Its sample ratio is missing. Keep these inputs fixed for this test. No Janus law is credited with either reading.

Assume that the proposed correction acts on a scalar angular signal before taking power. It is an isotropic average with nonnegative weights of total one, followed by any common nonzero gain. Assume the band powers before and after the correction are the same nonnegative sums of individual powers with fixed weights. This excludes mode mixing by a sky mask unless the reconstruction has removed it. A signed response, correlated source, separate band gains or different map from records to directions needs a new test.

## 2b · A necessary range

At degree $\ell$ the multiplier of such an average is the weighted mean of $P_\ell(\cos\theta)$ over its angular radii. To see this, turn the pole to the reading direction and average a degree-$\ell$ harmonic over longitude. Only its zero azimuthal component remains. Its value at angle $\theta$ is the value at the pole times the Legendre polynomial normalized at one.

Write $L=\ell(\ell+1)$ and $x=\sin^2(\theta/2)$. The Legendre equation in $x$ gives the series starting with one whose term ratio from index $k$ to $k+1$ is $-x(L-k(k+1))/(k+1)^2$. It stops at $k=\ell$. At one degree or less and $\ell\le84$, $y=Lx<.544$. Terms alternate with decreasing magnitude. The first band has multiplier at most one and strictly positive. In the second the terms through order three give

$$
P_\ell(\cos\theta)\ge 1-y+(1-2/1722)y^2/4-y^3/36 > .525 .
$$

Indeed $L\ge41\cdot42=1722$, and the displayed cubic decreases up to .544. No distribution within either band has been chosen. Squaring the multipliers gives an output ratio above $.525^2$ times the input. This also applies to any mixture of angular rings in this aperture.

## 2a · Uncertainty and a way to break the test

The table gives powers $X=1.4696\,10^{-7}$ and $Y=1.3223\,10^{-7}$. For a lower bound $r$ on the predicted ratio $Y/X$, use the signed difference $rX-Y$ and its variance $r^2V_X-2rV_{XY}+V_Y$. With $r=1.2910275$ the difference is 3.08 times the quoted standard deviation. Using the Level 8 sample instead gives 3.36. These are descriptive discrepancies holding the input fixed. The bands were inspected before choosing the test. They give no independent significance claim or estimate of extrapolation uncertainty.

At the central values a candidate using the extrapolated spectrum would have to place over 5.6 percent of its weight outside one degree even allowing the outer part multiplier −1. For outer weight $p$ the second-band multiplier is bounded below by $.525-1.525p$ since $|P_\ell|\le1$. This last inequality also follows from the addition theorem by Cauchy–Schwarz. The tail bound is necessary and may be far from sufficient.

Before treating this as a test of a particular law, recover angular separation with that law's own records. Calibrate its response and the source covariance on separate comparisons. Check the assumed band weights and predict a withheld band with that same angular calibration. A contact radius on the repair graph alone cannot establish the one-degree premise.
