# 2a to 2b · What the surface reports admit

## Two channels

For the limiting massless surface field, the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1032) uses $\alpha=\sqrt2\,{:}\phi^2{:}$ and $\beta=(4\pi/\sqrt3){:}\phi^4{:}$. For two real Gaussian readings X and Y at the same time, centre each power by its own measured variance. With $C=\langle XY\rangle$ the predicted cross moments are $4C^2$, $128\pi^2 C^4$ and zero for either mixed ordering. The formulas follow by pairing the factors between the two readings. They hold already at finite size for linear spatial averages, even if the dynamics is unrelated to relativity.

The first comparison estimated high moments by subtracting meter noise. It failed to resolve the fourth-power signal reliably. The estimates in `noisy_composites` include negative noise-subtracted results. Their errors condition on estimated widths. The [sharper follow-up](sharp.py) reads one terminal position per corner, across 65,536 fresh meter preparations with the 80-home load record unchanged. It uses the projection onto the full first positive triplet, evaluated at the first two corners of home 0 and normalized to unit coefficient norm. These are overlapping averages of the same sphere. Their labels are 0 and 16. The first half of the trials supplies the two variances and C. The other half supplies the products. Errors are 64-group delete-one jackknife estimates of the differences, including calibration.

| Channel | Prediction | Reading | Standard error of difference |
| --- | ---: | ---: | ---: |
| Square with square | 0.7283 | 0.7063 | 0.0195 |
| Fourth with fourth | 41.88 | 42.16 | 7.46 |
| Square with fourth | 0 | −0.159 | 0.256 |
| Fourth with square | 0 | −0.194 | 0.316 |

Setting the second fourth-power reading to zero would remove its correlation algebraically. This is a sensitivity check. No second apparatus was run in that check. This experiment measures powers of averages. Averaging a local power is a different measurement.

## A conditional interior interpretation

The [field result](FIELD.md) supplies smeared linear correlations in its stated limits. One can next take the continuum Wick products with independent regularization and the [history filter or many-patch limit](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1072). For a timelike surface frequency E and momentum p put $k=\sqrt{E^2-|p|^2}$. If the two channels have spectral weights $1/k,k$, zero cross weight and the required Gaussian limit, a translation preserving the weights with initial derivative $\beta$ is fixed by the paper's [normal translation theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1113).

$$
\Phi_z=\cos(kz)\alpha+\frac{\sin(kz)}{k}\beta.
$$

The theorem yields a massless 3+1D covariance. There is also a simple conditional de Sitter reading of that covariance. In a conformal chart take positive delay m, three coordinates y including the reconstructed depth, and the scalar $\Psi(m,y)=(m/R)\Phi(-m,y)$. Multiplying the flat covariance by the two gains gives

$$
 \frac{m\ell}{4\pi^2R^2\{|y-y'|^2-(m-\ell+i0)^2\}} .
$$

Calibrating the short-distance coefficient as one interval gives $ds^2=R^2m^{-2}(-dm^2+|dy|^2)$. With $u=y/m$, $f=\sqrt{1-|u|^2}$ and $T=-\log(m/m_0)-\log f$, this becomes

$$
 R^{-2}ds^2=-f^2dT^2+\frac{dr^2}{f^2}+r^2d\Omega^2,\qquad r=|u|<1.
$$

The [common scalar calibration](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1989) identifies the gain if changing centre preserves it, dilating the delays preserves central ordered correlations, and one local standard calibrates the interval. With constant gain the same underlying flat field has a flat reading. A detector's gain and an observer's clock must be identified independently. The derivation above is a conditional construction.

## What the clocks decide

[Spin trials](CLOCK.md) recover a three-component vector u from held qubit questions. The maximal Fisher information ruler and the paired-tally clock in the paper give precisely the spatial metric and lapse above in this space of preparations. Changing the tally rule changes the lapse. A measured qubit vector has yet to be identified with the position $y/m$ of the corresponding field event. In particular, a terminal probe at one interval on each sphere cannot establish the full temporal spectrum, the long history filter or the delay calibration.

As an additional check, [two-way tags](comparisons.py) time native routes between the same ten pairs used for spin likelihoods. Convert each one-way tag time to an optical distance in one common unit fixed on the first pair. Across levels 0 through 3 the numbers of other pairs missing the likelihood reading by over three propagated standard errors are 8, 8, 8 and 9 of 9. These are descriptive counts with a shared calibration. On the 1,280-home sphere the first pair reads 0.1671 in one hop. Another one-hop pair reads 1.7614. The [geodesic test](SKY.md) separately fails even without using the spins. Both failures concern gateway traffic. No conclusion about a different signal's clock or path follows.

The unresolved comparison is to define two distinguishable persistent recipients in the reconstructed field, compare a freely propagated signal between them in both directions on their own calibrated clocks, and predict a third recipient's time from the same radius and gain. The current records leave those comparisons open.
