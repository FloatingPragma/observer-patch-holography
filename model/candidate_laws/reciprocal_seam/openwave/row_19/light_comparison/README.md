# What four galaxy mass bins predict for weak lensing

The Kilo-Degree Survey team measured how background images align around foreground galaxies. In the heaviest mass bin the reported mean speed inferred from these shapes is **260.2 ± 6.2 km/s**. A compact source with the acceleration scale fitted to disk rotation gives **231.0–237.0 km/s** even allowing different galaxy mixtures at each radius. The result depends on how much ordinary mass the survey assigns to the lenses. [Survey tables and method](https://doi.org/10.3847/2041-8213/ad54b0) · [Calculation](measure.py) · [Predictions at six radii and their weighted means](results.json)

## Observers and calibration

The shape observers average components of background image ellipticity tangential to the measured lens directions. The input here is the published spherical deprojection of the tangential signal. It reports the speed a circular tracer would have in the inferred gravitational field. It supplies no Doppler measurement of the same galaxies. The mass estimates use lens photometry with stellar and gas calibrations. The conversions use the survey's flat cosmology with $H_0=73$ km/s/Mpc and $\Omega_m=0.2793$. These are static comparisons of catalogued images. No common clock or event duration enters.

Use all four unsplit mass samples of [Mistele et al., Tables 1 and 2 and Appendix A](https://arxiv.org/html/2406.09685v1), at every reported radius between 50 and 300 kpc. Those cuts are the authors' point-mass and conservative isolation choices. We condition on the published bin centres of 62.71, 85.24, 115.88, 157.52, 214.12 and 291.07 kpc. The [archived rows](../../../../../../code/cosmology/rar_deep_regime/compensation/trail_profile/inputs.json) agree with the [journal table](https://content.cld.iop.org/journals/2041-8205/969/1/L3/revision1/apjlad54b0t1_mrt.txt). The four speed averages computed at the printed statistical weights agree with Table 2 to 0.05 km/s. The mass-bin boundaries in log solar masses are 9, 10.5, 10.8, 11.1 and 11.5.

The [dark sector paper](../../../../../../cosmology/oph_dark_matter_paper.tex) gives the compact exterior profile under scale covariance and quadrature composition. The rotation calibration uses the [Spitzer Photometry and Accurate Rotation Curves fit](../../../../../../code/cosmology/rar_deep_regime/receipts/lensing_profile.json) $a_0=8.7504\times10^{-11}$ m/s². For the horizon comparison take $a_*=c^2/(2\pi R_{\rm dS})=8.546\times10^{-11}$ m/s² at the calibrated Level 202 radius. The factor $1/(2\pi)$ and exponential suppression are hypotheses. The independent [guard calculation](../active_profile/HORIZON.md) bounds the acceleration scale by $c^2/(32R_{\rm dS})$ if the horizon pays for the signs at the stated spatial resolution. The bound concerns that particular conversion of a measured score to active mass.

## The predicted reading of the light survey

Assume a spherical weak field with negligible slip, compact ordinary mass $M$ and excess enclosed mass $K r\exp(-b/r^2)$, with $K=\sqrt{Ma/G}$ and $b=GM/a$ on the exponential branch. Take $b=0$ for the unsuppressed comparison. The ordinary projected density contrast is $M/(\pi R^2)$. The projection of the excess mass into a cylinder is $K R\int_0^{\pi/2}\exp(-z\sin^2\theta)\,d\theta$ with $z=b/R^2$. This follows by summing spherical shells over the fraction inside the cylinder and integrating by parts. Subtracting its radial derivative divided by $2\pi R$ from its disk average gives

$$
\Delta\Sigma_A(R)=\frac{K}{2\pi R}
  \int_0^{\pi/2}(1-2z\sin^2\theta)e^{-z\sin^2\theta}\,d\theta .
$$

Multiplying an isothermal shear by the local exponential gives a different result. Under the survey's ideal spherical deprojection, the total yields

$$
4GR\int_0^{\pi/2}\Delta\Sigma(R/\sin\theta)\,d\theta
=\frac{GM}{R}+GK e^{-z}.
$$

For a direct check, expand $(1-2q)e^{-q}$ in powers of $-q$. The coefficient $(2n+1)/n!$ multiplies the product of the integrals of $\sin^{2n}$ and $\sin^{2n+1}$ on $[0,\pi/2]$, which equals $\pi/[2(2n+1)]$ by integration by parts. The series converges uniformly over both angles. The test suite also integrates the projected shear numerically. This comparison adopts the authors' interpolation and outer extrapolation uncertainty on their deprojected speeds.

## Eliminating the unknown lens weights

The lens weights may change with radius. Write $M_0=10^{11}M_\odot$, $t=\sqrt{M/M_0}$, $A=GM_0/R$, $B=\sqrt{GM_0a}$ and $u=At/B$. The survey speed at one radius obeys $V_R^2=\langle Y(t)\rangle_R$ with $Y(t)=At^2+Bt\exp(-u^2)$. In the unsuppressed case replace the exponential by one, allowing $B=0$ for ordinary matter alone. Let $x_R=\sqrt{\langle t\rangle_R}$. The [survey mass convention](https://arxiv.org/html/2406.09685v1#A1) gives one constraint on the six unknown moments,

$$
\sum_R w_R x_R=(M_{\rm eff}/M_0)^{1/4},\qquad
V_{\rm flat}=\sum_R w_R V_R,\qquad w_R\propto\sigma_{V_R}^{-2},\quad \sum_R w_R=1.
$$

The calculation keeps the finite $GM/R$ term. Treating every lens as a point with mass $M_{\rm eff}$ would in general miscalculate it.

For $0\le u\le0.42$, $D(t)=Y(t)/t$ is increasing and concave, and $Y$ is increasing and convex. Indeed $D'=A(1-2u e^{-u^2})$ and $Y''=2A[1-u(3-2u^2)e^{-u^2}]$. The subtracted term increases to less than 0.933 on this interval. Let $D_c,Y_c$ be the straight lines between the values at the two mass limits in $t$. Jensen's inequality and the chord bounds give

$$
L_R(x_R)=x_R\sqrt{D_c(x_R^2)}\le V_R \le \sqrt{Y_c(x_R^2)}=U_R(x_R).
$$

The lower function is convex and the upper one concave. Their respective squared forms are $c x^2+d x^4$ and $c' x^2-d'$ with nonnegative coefficients. For either $F=L$ or $F=-U$, a common slope $s$ gives

$$
\sum_R w_R F_R(x_R) \ge s (M_{\rm eff}/M_0)^{1/4}
 +\sum_R w_R \min_x [F_R(x)-s x] .
$$

The one-dimensional minima use the mass bin at each radius. The slope is chosen so the minimizers reproduce the weighted mass moment at printed weights. No lensing speed enters its choice. A linear weighted average with independent intervals for unnormalized weights reaches its extreme at a corner, since varying one weight gives a monotone fractional linear function. Testing all 64 corners covers rounding of the six statistical errors by 0.005 km/s. We allow 0.005 dex rounding on $\log_{10} M_{\rm eff}$. Individual radial limits in the receipt condition on printed weights and let all the other radii vary. Their extrema need not hold simultaneously.

## Comparison

Speeds below are in km/s. The model intervals round outwards and cover mass mixtures under the stated calibration. The quoted observational errors are statistical. The deprojection column rounds the adverse weighted sum of the published systematic errors upwards.

| $\log_{10}(M_{\rm eff}/M_\odot)$ | Measured | Deprojection | Ordinary only | Rotation fit | Horizon ratio | Horizon ratio with exponential |
|---:|---:|---:|---:|---:|---:|---:|
| 10.10 | 137.3 ± 11.5 | 3.50 | 19.1–26.0 | 111.3–113.6 | 110.6–113.0 | 110.6–112.7 |
| 10.66 | 182.1 ± 10.8 | 3.60 | 36.8–40.1 | 155.9–157.9 | 155.0–157.1 | 154.7–156.5 |
| 10.96 | 204.7 ± 8.2 | 4.50 | 52.9–57.9 | 187.7–190.8 | 186.7–189.8 | 185.9–188.3 |
| 11.29 | 260.2 ± 6.2 | 3.12 | 76.9–86.6 | 231.0–237.0 | 229.8–235.8 | 227.9–231.6 |

For the highest mass bin, lower the measured mean by 0.05 km/s for rounding and by 3.111 km/s for deprojection. The excess over the exponential ceiling exceeds **4.07** statistical errors even taking 6.25 km/s per error. The unsuppressed horizon ceiling misses by **3.40** errors, so every further attenuation of the squared-speed excess also misses under these assumptions. Raising all masses by 0.1 dex at fixed membership raises the exponential ceiling to 246.51 km/s and cuts the discrepancy to 1.70 errors. This shift is a sensitivity test on total mass motivated by the survey's stellar mass-to-light uncertainty. The largest ordinary acceleration rises from $1.121$ to $1.412$ in units of $10^{-11}$ m/s², above the $1.2$ deep cut. Applying the profile there requires the assumed continuation. The rotation bootstrap upper scale with the same mass shift permits a ceiling of 262.55 km/s.

More generally, suppose the excess in squared speed is bounded by $\sqrt{GMa}$ at every sampled lens and radius. The unsuppressed upper bound applies at any radial shape under this ceiling. Lowering the measured mean by a further two statistical errors leaves 244.54 km/s. The highest mass bin then requires

$$
\max_{\rm lens,\,R}\frac{[(V^2-GM/R)_+]^2}{GM}\ \ge\ 1.0128\times10^{-10}\ {\rm m/s^2}.
$$

If actual masses may be as high as the catalogue masses raised by 0.1 dex, the lower bound is $7.399\times10^{-11}$ m/s². Monotonicity of the ceiling in mass makes the maximum allowed mass the favorable choice for every lens. The thermal sign ceiling of $1.678\times10^{-11}$ m/s² misses even with this allowance in all four stacks.

These are conditional distances from the quoted readings. The weights use the quoted errors, the release lacks a full error model for the ordinary mass inventory, and the sample shares imaging with the other Kilo-Degree Survey comparison. No combined significance follows. Gas, line-of-sight structure, isolation, optical stress and distance calibration could alter the inference.

## Scope and replay

The comparison is retrospective. The survey results and the mismatch of a different Kilo-Degree Survey reduction with the rotation calibration were known. The [aperture energy analysis](../../../../../../code/cosmology/rar_deep_regime/compensation/README.md) and [two-radius trail test](../../../../../../code/cosmology/rar_deep_regime/compensation/trail_profile/README.md) use the Table 1 data. The calculation here adds the Table 2 moment constraint on all six radii. The reference tree is `499753f980ea002f865d1d8f1faf2e5e997fd12e`. The [published criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion) asks for the excess gravity from the model’s own source with amount and profile never fitted. It tests the projection of the specified profiles. Deriving their normalization and shape from measured overlaps and establishing the required optical metric on Reciprocal Seam are independent physical obligations.

The thermal comparison uses the archived [guard receipt](../active_profile/receipt.json) at receiver 1597173365, with guards 1597173357 and 1597173370. The manifest SHA-256 values checked for release `20261203-electric-seams-v1` are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` for radius 3000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` for radius 7904. They contain the same opening. The [horizon calculation](../active_profile/horizon.py) supplies the conversion assumptions. No local guard measurement is a measurement of a galactic lens.

Run `python3 -B measure.py` in this directory for a read-only replay. Use `--write` for explicit regeneration. Run `python3 -B -m pytest -q test_light_comparison.py` with SciPy for the projection, input, mixture and optimization checks.
