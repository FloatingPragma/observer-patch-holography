# The source may move inside the survey

**The interior need never be held still.** To first order, compare the area of a shell of freely released clocks with the same release on the blank. The average inward signal depends on the enclosed rest curvature and a single normal stress at the boundary. Interior pressure can be as large as the energy. Its contribution cancels the time variation of the geometry of the survey.

Two separate results enter. On the regular Reciprocal Seam chart, two disk groups estimate the phase work to within 3.425% for every nonzero launch in a 122-dimensional class at three ages. On a reconstructed spacetime, the theorem below transfers the corresponding **calibrated fixed-volume** readings to a release and, with additional exterior data, to a light comparison. The calculation on the chart does not identify its disks as those proper regions.

[Launch bounds](bounds.json) · [Interval calculation](read.py) · [Source checks](test_shell_source.py) · [Scalar proofs](Shell.lean) · [Independent spacetime checks](METRIC.md) · [Timed light test](LIGHT.md)

## From a moving interior to a released shell

Use a smooth first variation about common flat spacetime in three spatial dimensions, signature $-+++$, with time in length units. Subtract the common vacuum. Synchronize a shell of clocks at rest to leading order and let it fall freely. At nearby equal proper times compare its area with the blank and infer $r_{\rm area}=\sqrt{A_{\rm released}/(4\pi)}$. Its second derivative at release is $\bar a$, positive outward. This is an angular average. Spherical symmetry is needed to predict every radial direction from this one mean.

Use Cartesian labels for the calculation. Let $K=\delta G_{00}$, $P_{ij}=\delta G_{ij}$, $V,A$ the **changes at fixed labels** in proper volume and boundary area, and $R$ the blank radius. The geometric identity of the [two-survey argument](../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) on each slice gives
$$
 F=2V-RA=\tfrac12\int_{B_R}(R^2-|x|^2)K\,d^3x .
$$
This combination is invariant under a common first-order change of the boundary label. The linear contracted Bianchi identity gives $\ddot K=\partial_i\partial_jP_{ij}$. Integrating by parts twice, the weight vanishes at the boundary and its gradient there is $-Rn$. Hence
$$
 \ddot F=R\oint P_{nn}\,dA_0-\int{\rm tr}\,P\,d^3x .
$$
No equilibrium assumption enters this calculation.

For the metric variation $h$, initially stationary geodesics have coordinate acceleration $a_i=\partial_i h_{00}/2-\dot h_{0i}$. Linearized Ricci gives $\delta R_{00}=-\partial_i a_i-\ddot h_{ii}/2=(K+{\rm tr}\,P)/2$. At fixed labels $V=\tfrac12\int h_{ii}$. The acceleration of the area radius is the mean normal coordinate acceleration plus $\ddot A/(8\pi R)$, since changing the radius by $\delta r$ contributes $8\pi R\delta r$ to the area. Tangential divergence integrates to zero. Changing the time parameter to the initially resting clocks affects only higher orders. Combining the three identities gives
$$
 \boxed{-8\pi R^2\bar a=\int_{B_R} K\,d^3x+R\oint P_{nn}\,dA_0 .}
$$
Thus the static pressure trace is replaced by a boundary reading even for a moving interior. The acceleration is that of a **released** shell. Constraining it to keep the same area after release would remove the observable. The spherical specialization agrees with the [Misner–Sharp acceleration relation](https://arxiv.org/pdf/gr-qc/0107054#page=5). The [exact polynomial controls](METRIC.md) exercise the shifts, moving area and pressure separately.

## The shortest implication to test

Let $s_a,s_b$ be entropy variations compared at equal proper volume, and let $e_i=s_i-\eta F_i/i$ be the stationarity residual at each radius $i=a,b$. Require $0<a<b$, $K$ supported inside $a$, and a calibrated positive area density $\eta$. At the same age the second moment cancels even when its time derivative is large. At any enclosing release radius $R$ with the same enclosed integral,
$$
 -8\pi\eta R^2\bar a=
 \frac{2(bs_b-as_a)}{b^2-a^2}+
 \frac{2(ae_a-be_b)}{b^2-a^2}+\eta R\oint P_{nn}\,dA_0 .
$$
This avoids differentiating noisy entropy data. For a positive first term to resolve attraction it must exceed the sum of bounds on the last two terms and all transfer, support and linearization errors. The [Lean checks](Shell.lean) keep these errors explicit. The differential geometry is analytic.

An observer at rest and two observers boosted oppositely along the normal with Lorentz factor two have local contractions $k_0=K$ and $k_\pm=4K+3P_{nn}\pm4\sqrt3\,G_{0n}$, using the variation of $G$. Thus $6P_{nn}=k_++k_- -8k_0$. The difference tests flux. No identification of a local screen direction with a boost is assumed. It must be established by the observers' clock and range records or replaced by a proof of the rim condition.

If the same preparation gives the ordinary first law $s_i=2\pi\int D_i\,\rho$ in these units, with $D_i=(i^2-|x|^2)_+/(2i)$, zero residuals and zero rim stress give $\bar a=-M/(4\eta R^2)$ for enclosed energy $M$. The required $G=1/(4\eta)$ still needs the independently measured conversion of proper area and the identification of the source with the energy of the weighed body. This argument does not transfer an arbitrary pulse calibration to a mass.

## What the two observer groups can already establish

Use the paired counts, c5 blank and canonical reports of the [disk experiment](../../NOTE.md). Here $c=1/\sqrt6$ face pitches per paired count. Divide work per count by $c$ for time in length units. For each period 192 and 384 choose arbitrary real streams $q_0,u$ on the 61 central faces of radius four. With face Laplacian $H$, set $P_0=Hu$ and $z_0=q_0+P_0/6$. These are **prepared displacements** in normalized canonical units. The coordinates are independent since no nonzero constant is supported on that set. Magnetic flux sums to zero. The earlier one-tour launch is included. No claim is made that every real pair is an unbooked material process.

Use opposite signs equally often among occupied copies and hide the sign. At ages 0, 1 and 2 all displacements fit inside radius seven since each step increases the support by at most one. Compare entropy slopes at zero occupancy on the same disks of 241 and 931 faces. Let
$$
 {\cal E}_n=\frac{c}{\pi}\frac{b\sigma_b(n)-a\sigma_a(n)}{b^2-a^2}.
$$
Identifying the slopes with $s_i$ requires the proper surveys above. Use both conserved [work calibrations](../../SUPPORT.md) without fitting either one. For eigenvalue $\lambda$ of $H$, set $A_\lambda=1-\lambda/36$ and $\theta=2\arcsin(\sqrt\lambda/6)$. Per unitary Fourier mode,
$$
 W_{\rm local}=(\lambda|q_0|^2+A_\lambda|P_0|^2)/6,
 \qquad W_{\rm phase}=W_{\rm local}\,\theta/\sin\theta .
$$
The second calibration uses the positive branch of the measured recurrence. Identifying this spatially nonlocal generator with a local gravitational stress would be an extra step.

The enclosures hold for **all nonzero real superpositions** in the specified family. The last column bounds the drift relative to conserved phase work.

| Period | Age | $\mathcal E_n/W_{\rm phase}$ | $\mathcal E_n/W_{\rm local}$ | $(\mathcal E_n-\mathcal E_0)/W_{\rm phase}$ |
|---:|---:|---:|---:|---:|
| 192 | 0 | 0.966895–1.010885 | 1.027648–1.204854 | 0 |
| 192 | 1 | 0.966900–1.010872 | 1.027621–1.204853 | −0.001186 to 0.001155 |
| 192 | 2 | 0.966914–1.010833 | 1.027539–1.204847 | −0.002399 to 0.002273 |
| 384 | 0 | 0.965755–0.999615 | 1.015819–1.201447 | 0 |
| 384 | 1 | 0.965759–0.999615 | 1.015811–1.201445 | −0.001233 to 0.001208 |
| 384 | 2 | 0.965770–0.999615 | 1.015785–1.201440 | −0.002483 to 0.002382 |

This isolates **total work**. It can agree closely even when the [change in spatial second moment](../moment/NOTE.md) misses by tens of percent. The two operations subtract different terms. The total is positive even though the [silent annulus](../NOTE.md) excludes taking that excess as a fixed-volume reading when the annulus alone fixes its spatial geometry.

The interval calculation extends the [electric support proof](../../support.py) to both quadratures and the transfer between them. Use the same integer orthogonal bases of the sixfold rotations and reflections. The parity blocks of harmonics one and two are related by rotation minus inverse rotation, whose square there is $-3I$. The transfer and the two forms commute with those symmetries. In each sector use dual coordinates for $q,P$, dividing the projections by the squared norms only for $q$. Condition out total flux. If $X,Y$ are the conditional blank covariances and $XY=R\,{\rm diag}(\nu^2)L$, the two Gibbs blocks are
$$
 YR\,{\rm diag}(w)L,\qquad R\,{\rm diag}(w)LX,\qquad
 w=\nu^{-1}\log[(\nu+1/2)/(\nu-1/2)] .
$$
The cost is half the quadratic form. Transfer by $z=q+P/6,\ P'=P-Hz/3,\ q'=z+P'/6$. Pull both disk forms back to the **same** initial streams. With Arb at 165 decimal digits check positive pivots of $\mathcal E_n-lW$ and $hW-\mathcal E_n$ using exact millionths for $l,h$. Apply the same check to the difference of forms to bound drift. Floating eigenvalues only propose brackets. The tests independently reconstruct the raw fields and work in all eight sectors by Fourier propagation and check the single tour separately.

## One coefficient for both rows

On a spherical exterior with $K=P_{nn}=0$, the integrated curvature $\mu(T)=\int_{B_R}K/(8\pi)$ gives the shell acceleration $-\mu(T)/R^2$. In polar areal coordinates the radial length coefficient is $1+\mu(T)/r$ and the lapse $1-\mu(T)/r$ to first order after a common clock normalization. This follows from the radial Einstein components, as in the [time-dependent spherical calculation](https://arxiv.org/pdf/1004.1456#page=6). A time-dependent coefficient allows flux. No ordinary vacuum evolution with variable mass is claimed.

In the [light comparison](LIGHT.md) a positive coefficient throughout the flight also implies a positive proper round-trip delay and inward bending. The comparison uses both endpoint bearings. On a supplied changing exterior, direct null shooting agrees with the first-order predictions to within $3\times10^{-9}$ after extrapolation. This checks the implication. It does not turn three ages on a flat disk into a measured spherical exterior or establish the clock, free-release and null-ray identifications. No optical signal in that control is a measurement on the Reciprocal Seam chart.

Run from RER with NumPy, SciPy, SymPy and python-flint.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell
for t in read metric light; do python3 -B -W error -m "$m.$t" --verify; done
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Shell.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
