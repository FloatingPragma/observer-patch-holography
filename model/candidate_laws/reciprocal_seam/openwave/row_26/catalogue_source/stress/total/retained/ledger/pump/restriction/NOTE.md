# One powered rim has a finite modular reading

**Keeping just one of the two driven rims makes its oscillator blank faithful.** The observers can read the modular energy from two calibrated squares on separate trials. A 9-bit occupation counter has the same initial entropy slope within $2^{-240}$ nats. Giving the receiver one more voltage increases the slope by over 0.08 nats even though this voltage alone carries zero signal and its edge contribution is exactly zero.

[Transfer](../NOTE.md) · [Previous electric measurement](../modular/NOTE.md) · [History bound](../modular/history/NOTE.md) · [Replay](read.py) · [Ranges](readings.json) · [Tests](test_restriction.py) · [Lean scalar implications](Restriction.lean)

Use the six hidden signed deliveries of the confined source after all four drives, with exactly the same undriven blank. The contacts are from Level 202 release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are calculated follow-ups on that geometry. No occupation measurements are claimed in the archive.

The [time-window test](band/NOTE.md) keeps flux readings at further appointments on the same rim. They more than double the response. Its growth is incompatible with the tested duration rule.

## What the receivers can compare

At any matched c3 and c6 wait after launch, the first receiver keeps only the signed electric sum $X=C_0^\top E$ and the flux $\Phi_0$ around face **77348**. Keep the two quadratures
$$
 X,\quad Y=\Phi_0-X/6,\qquad [X,Y]=108i .
$$
The second driven face, 77458, is omitted. Measuring both differences of the two faces would recover the full pure mode and destroy the finite logarithmic comparison.

A second receiver gets the same access plus $Z$, five times the centered electric reading from **1360241243 toward 1360241240**, between faces 77339 and 77352. Use the same fixed gradient subtraction on both arms. This contact is disjoint from the six rim contacts. $Z$ commutes with the retained pair. Neither driven face touches it. Its distribution and every binned central probability have **zero change** for every delivery. Thus the central probability variation paired with any fixed edge weights, including log dimensions, vanishes. This tests the central term of this particular restriction. It assigns no dimensions to a physical gravitational boundary.

There is an important control. On the rim orient each voltage with the face. Five seams border 77339 and one borders 77352. Six times that last voltage minus $X$ gives $Z$ after centering. The [replay](read.py) checks that the difference of the two prescriptions is killed by $C^\top$ and hence has zero c5 variance. All five duplicate readings agree after centering for the same reason. A receiver already keeping the six separate voltages can infer $Z$ and gains **nothing** from receiving it again. The positive comparison starts with only the aggregate and the flux.

## Calibrate on the blank

In units of nine write the symmetrized blank covariance of $(X,Z)$ as $H=\begin{pmatrix}u&c\\c&v\end{pmatrix}$ and that of $Y$ as $t$. $Y$ has zero symmetrized covariance with both. Compare independent repetitions of each square and of the commuting electric product. The second receiver subtracts the predictable part of the first voltage,
$$
 X_* = X-(c/v)Z,\qquad u_*=u-c^2/v .
$$
The blank is Gaussian. Thus the independent central record now factors from the retained pair. Since $Z$ never shifts, this factorization persists on the mixture. Use $(X_b,b)=(X,u)$ or $(X_*,u_*)$ throughout. The c4 bracket is unchanged.

For every completion of the measured chart the [rational enclosures](readings.json) give
$$
 16.50<u_*<u<16.77,\quad 2.186<t<2.205,\quad
 c>0.3,\quad 0<v<22.5,\quad u-u_*>1/250 .
$$
Hence the normalized symplectic eigenvalue $\nu=\sqrt{bt}/6$ lies strictly between **1.00095 and 1.0135**. The one-mode blank has a geometric occupation distribution. Indeed rescale $X_b,Y$ to equal-variance canonical coordinates with bracket $i$. Their covariance is $(\nu/2)I$, so the centered Gaussian is the thermal oscillator with mean occupation $n_0=(\nu-1)/2$. Its number operator and logarithmic price are
$$
 N+1/2=\frac{\nu}{36}\left(\frac{X_b^2}{b}+\frac{Y^2}{t}\right),
 \qquad \beta=\log\frac{\nu+1}{\nu-1}\in(5,7.7).
$$
In particular $-\log\rho_0=\beta N+\text{constant}$ on this oscillator. Neither the blank nor the detector uses the desired gravity coefficient.

## Predict held readings

For the post-drive displacement $E=x(C_0-C_1)$, $B=y(e_0-e_1)$ the retained pair shifts by $(6x,y-x)$ in **both** experiments. Its mean squared shifts over the signed tickets are $9K(36/\sqrt5,\sqrt5)$ with $K=722/\sqrt5$. The cross moment is zero, and free waits preserve these moments. For either receiver the exact slope of expected blank surprisal per occupied fraction is
$$
 S_b=\beta\,\Delta\langle N\rangle
 =K\,\frac{\nu\beta}{4}\left(\frac{36}{\sqrt5\,b}+\frac{\sqrt5}{t}\right),
 \qquad 2.46K<S_b<3.91K .
$$
It can be estimated with the two squares on separately prepared trials using a supplied quadrature analyser. No simultaneous readings of incompatible quantities are used. For positive occupancy the expected blank surprisal and the actual entropy are separate quantities.

The improvement has a fixed sign. As $b$ falls, $\nu\beta=2\sum_{k\ge0}\nu^{-2k}/(2k+1)$ increases. The parenthesis increases by more than $1/5000$ by the variance bounds. Thus $S_{u_*}-S_u>K/4000>0.0804$ nats. [Lean](Restriction.lean) checks the regression identities, strict variance reduction, scalar gain implication and the fixed central weight cancellation. This is a nonlinear number measurement. The [Gaussian history ceiling](../modular/history/NOTE.md) concerned entropy of linear Gaussian outcomes.

**Equal-work control.** Choose only the second ticket $(57,-19)$ or only the first $(57,-57)$, still hiding the sign. Both retain 722. At launch $x$ is respectively 0 and $-38$. The initial score difference is
$$
 S_{\mathrm{second}}-S_{\mathrm{first}}
 =\frac{\beta\nu}{36}\,38^2\left(\frac{5}{t}-\frac{36}{b}\right)>17\text{ nats}.
$$
[launch_gap](Restriction.lean) verifies this lower bound on the calibration interval. The separate preparations need not have stationary moments. This control distinguishes the measured modular cost from a fixed multiple of total work on every preparation. The common stationary prediction uses the specified mixture.

## A finite first variation

A supplied calibrated number analyser records $\min(N,511)$. Every blank outcome has positive probability. Write $p_j$ for its probability and $q_j$ for that on delivery. The counter entropy has slope $-\sum_j(q_j-p_j)\log p_j$ since the total probability change is zero. Its entropy differential at zero delivery fraction is exactly the derivative of the expected **coded** blank surprisal, by differentiating the finite sum. This gives an operational first law for this code without assuming an entropy derivative for an infinite oscillator.

For each displacement, including after any wait, $5x^2+(y-x)^2=18\cdot722$. Its added mean occupation $\eta$ is below 168 by the displayed quadratic, and $n_0<0.007$. A displaced thermal number has
$$
 \mathbb E[2^N]=\exp(\eta/(1-n_0))/(1-n_0)<2^{256}.
$$
To see this, average a coherent Poisson count over complex Gaussian amplitudes of variance $n_0$ centered at the displacement. The centered mixture gives the geometric blank by integrating the phase and radius. Translation adds the displacement. For $j\ge511$ the lost blank surprisal in clipping is $\beta(j-511)-\log(1-e^{-\beta})\le9\cdot2^{j-511}$. Adding the blank and delivered errors gives less than $2^{-240}$ nats in the slope. [Tests](test_restriction.py) compute all 512 probabilities by an independent recurrence at three waits on two numerical matrix extensions. These are design calculations at exact calibration, with no sampling precision or native occupation counter assumed.

## Why the covariance bounds do not need the rest of the sphere

Put $D=CA^{-1/2}$, $F=DD^\top$, $L=D^\top D$. On the registered chart both spectra lie in $[0,12]$ by the squared difference bound on each incident seam and at most $6A_f$ such incidences per face. Completing the square in c4 replaces $A^{1/2}B$ by $A^{1/2}B-D^\top E/6$. On a singular mode of squared singular value $s$ the electric stiffness is $1-s/36$, the shifted magnetic stiffness is one and the bracket magnitude is $18\sqrt s$. Thus c5 gives the two variances divided by nine as
$$
 f(s)=\sqrt{s/(1-s/36)},\qquad g(s)=\sqrt{s(1-s/36)}
$$
with zero symmetrized cross covariance and fixed central backgrounds. For the two electric columns $R$ use the rim sum and its local expression for $Z$. Then $H=R^\top f(F)R$, $t=g(L)_{00}$.

[certify](read.py) checks polynomial envelopes for $f,g$ by exact real-root counts after squaring with signs checked. Only electric moments through degree three and magnetic moments through degree four enter. $FR$ uses complete faces 0, 2, 3 of the chart. All their opposite faces are known, so $R^\top F^3 R=(D^\top FR)^\top(D^\top FR)$ uses no unseen contacts. Likewise $L^2e_0$ is known. The replay computes the diagonal moments via the similar rational matrix $A^{-1}C^\top C$. The Schur complement of the lower electric matrix bounds $u_*$ by minimizing over the regression coefficient. For the cross term, write the matrix interval as $M-P\le H\le M+P$. The error in $M_{12}$ is at most $\sqrt{P_{11}P_{22}}$ by polarization.

These two nested sets of records do **not** establish two proper radii. Both omit the second face flux. The increase is less than a factor of two. It cannot represent a doubling of proper radius around a fixed enclosed nonnegative source under one common conversion. The [Einstein first law](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) still needs the spatially weighted complete stress on the same region, together with the physical edge identification and proper fixed-volume response for the geometry argument.

Run in RER with the archive mounted for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.restriction
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Restriction.lean")
~~~
