# How much shared information could support a galaxy?

An observer compares the change in the entropy of shared reports over successively larger surveyed balls. On a weak, stationary, spherical branch this comparison bounds the excess speed a second observer would infer from spectra. A third observer can test the same excess in the bending of light. In NGC 3198, fourteen measured outer speeds require an entropy response at 44.08 kpc between approximately **1.124 and 1.430 parts in ten million** of the ordinary area calibration, under the assumptions below.

[Finite proofs](Aperture.lean) · [Calculation](aperture.py) · [Inputs and results](readings.json)

## Predicting motion and light from a proper survey

Use $c=\hbar=1$ and $G=1/(4\eta)$. On a common static branch, a survey team A identifies a central receiver and concentric balls by ranges and angles. Each station compares receive and return ticks of the same signal on its own clock. Use proper radii at the common flat reference, to leading order in a weak perturbation. Optically inferred radii need the same distance calibration. A subtracts the ordinary source at each radius. Let $s_R$ be the resulting first variation of the shared information in nats at fixed proper volume. The unit preparation change, sources and ordinary energy account must agree throughout.

Assume the [integrated proper-ball identity](../../experiments/modular_monopole/) with the calibrated area response, stationary total record and a cold, nonnegative spherical excess. In particular require this identity throughout the survey, beyond any small-ball derivation. The ordinary component may have its own disk geometry. With $\mu(r)=GM_x(\le r)$ the excess mass length, define

$$
C_R=\eta A_R=\pi R^2/G,\qquad f_R=s_R/C_R,\qquad
Y(R^2)=R^3 f_R=\int (R^2-d^2)_+\,d\mu(d).
$$

This uses the diamond weight $(R^2-d^2)_+/(2R)$ in the first law $s_R=2\pi\int D_R\,dM_x$. A calibration on uniform matter alone requires a test of this weight on displaced matter. Changing the preparation and keeping equal enrolled hops does not identify equal proper volume. Pressure or slip requires additional contractions of the stress on moving clocks. [Local gravity theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

For $a<b$ the finite difference $D_{ab}=[Y(b^2)-Y(a^2)]/(b^2-a^2)$ lies between $\mu(a)$ and $\mu(b^-)$. Each shell contributes its full mass inside $a$, a fraction between the two radii and zero from $b$ outwards. The [finite inequality](Aperture.lean) uses a weak upper bound including the shell at $b$. Thus for several radii, nonnegative, nondecreasing consecutive secants, including the origin with $Y(0)=0$, are necessary. They also suffice for an ideal shell representation. Put the first secant at radius zero as mass, then put each increase at the left endpoint of its interval. The resulting continuous piecewise linear function of squared radius interpolates every reading.

* **Motion.** At an observed radius $b$ between $a$ and $c$, the two neighboring secants bracket $b(v^2-v_b^2)$, where $v_b$ is the independently modeled baryonic circular speed. Observer O uses opposite line shifts at the same inclination to test the speed. For a smooth profile $\mu(R)=Y'(R^2)$, so $v^2-v_b^2=(3 f_R+R f'_R)/2$. The prime on $Y$ differentiates in squared radius, that on $f$ in radius. An area-proportional response therefore yields a flat excess squared speed. The same measurements predict inward excess release acceleration $\mu(b)/b^2$.
* **Light.** Assume negligible slip and a weak isolated lens. For a physical impact $b$, a shell at distance $d$ projects a fraction $p_b(d)$ into the cylinder. This is one inside and $1-\sqrt{1-b^2/d^2}$ outside. Hence observer L predicts $\widehat\alpha_x(b)=4\int p_b(d)\,d\mu(d)/b\ge4D_{ab}/b$. The absolute bending requires the outer profile or a bound on its tail and an independently calibrated lens geometry. The lower bound survives an arbitrary positive extension. Image angles require the angular distance factors. [Optical transfer](../active_profile/README.md#a-prospective-light-test-without-a-fitted-profile)
* **Errors.** If $|s_R^{\rm read}-s_R|\le E_R$, each secant has allowance $G(bE_b+aE_a)/[\pi(b^2-a^2)]$ at fixed radii and calibration. This includes stationarity, response and omitted higher orders when included in $E_R$. Propagate a range or calibration box by extremizing the same quotient on the box with ordered radii. Use the lower secant minus its allowance and the upper secant plus its allowance. A negative upper endpoint excludes a nonnegative excess. For speed take the square root after adding baryonic squared speed. For bending multiply the lower mass limit by $4/b$. The catalogue test uses no added uncertainty in the theoretical transfer.

A measurement over a finite annulus also removes both unknown moments of the unresolved interior. If $d\mu/dr=w$ is constant only between $r$ and $4r$, direct integration gives $Y(R^2)=2wR^3/3+qR^2+k$ there. The constant $q$ is $\mu(r)-wr$ and $k$ carries the interior second moment. The finite combination

$$
w=\frac{3}{14}(16f_{4r}-10f_{2r}+f_r)
$$

cancels both, as checked by `area_speed`. An unresolved point mass gives zero. A flat total excess requires $q=0$ as well. With a compact baryonic mass $M_b$ and that extra condition, $a_0=w^2/(G M_b)$. Constancy of this number across sources needs its own evidence from the survey. This inference uses no detector count per unit radius or de Sitter heat price.

## A limit on a single shared verdict

The [guard experiment](../active_profile/) compares the joined loads of owners 1597173357 and 1597173370 with receiver 1597173365's local reports. The two Level 202 cuts share the same preparation. Three disjoint Level 2 receivers, 14, 202 and 149, allow a product control. In the commissioned, heralded bank, keeping each guard's stock marginal within its electric class leaves a residual information price $S_i$ in bits. It is $\pm1/4$ on four openings each and zero on 124. Its variance is $1/264$. We check the [acquisition digest](../active_profile/receipt.json) and the three manifest hashes for release `20261203-electric-seams-v1`. The product test enumerates the score sums. These panels do not survey proper galactic radii.

Consider a specific extension to a surveyed ball. Its omitted response is the sum of those prices over $N$ independent panels at ordinary reference. Normalize the prepared change by $p'_0=p_0 u$, with $\mathbb E u=0$ and the same ordinary controls. Write $F=\mathbb E u^2$ for the Fisher information at this normalization and $S=\sum S_i$. The first variation and Cauchy inequality give

$$
s_R=(\ln 2)\mathbb E[uS],\qquad
s_R^2\le (\ln 2)^2 F V,\qquad V=\mathbb E S^2=N/264.
$$

A single fair binary verdict $B\in\{-1,1\}$ at this aperture gives $u=\mathbb E[B\mid\text{opening}]$ when $p_t$ interpolates the two verdict-conditioned banks with weights $(1\pm t)/2$. Thus $F\le1$, even if the decision uses every opening jointly. Independent local verdicts varied together can give larger $F$. An arbitrary change of the parameter would rescale both $F$ and $s_R^2$. The numerical test concerns this unit variation applied in the linear gravity response.

Grant the active positions for free. The expected cost of the independent fair signs is then $2 N\ln 2/33=16(\ln 2)V$ nats. **Assume this cost fits into $C_R$ on the same aperture.** This is an extra local capacity assumption. Stationarity of entropy plus area at fixed volume does not imply this budget. With the budget we obtain

$$
s_R^2\le F C_R\ln 2/16,\qquad
F\ge 16 C_R f_R^2/\ln 2.
$$

At $R=2r$, positivity gives $3\pi r\mu(r)\le2G s_{2r}$. Consequently $9\pi\mu(r)^2\le G F\ln 2$. With $F\le1$ the mass inside $r$ cannot exceed 0.15658 Planck masses. If the absolute difference between the diamond charge and scored response is bounded by $E_{2r}$, add $2G E_{2r}/(3\pi r)$ to the mass-length ceiling. [Lean](Aperture.lean) checks the exact inequalities. This restricts the simultaneous assumptions of independent guard prices, one fair verdict, the local budget and the stated physical transfer. It allows distinct local responses, correlated sources and other preparations to be tested separately.

## What the observed speeds require

The [SPARC catalogue](https://arxiv.org/abs/1606.09251) test uses the [shared mass models](../../experiments/modular_shell_response/rings.py), central distances and inclinations, signed squared speeds, disk and bulge weights 0.5 and 0.7. Keep quality at most 2, inclination at least 30 degrees and $0<g_b<1.2\times10^{-11}$ m/s². Each quoted speed box gives an interval on $\mu(r)=r(v^2-v_b^2)/c^2$ after restoring units. The running maximum of lower endpoints and the reverse running minimum of upper endpoints bound any nondecreasing excess. Their crossing rejects that source class. Since $Y(R^2)=\int_0^{R^2}\mu(\sqrt x)\,dx$, the smallest possible integral takes the lower envelope at each left endpoint, starting at zero. The supremum takes the upper envelope at each right endpoint. Both follow by placing shell increments at radius boundaries or approaching them from the appropriate side. The ranges for different radii need a common interpolant for a joint prediction.

Of 1,240 rings in 121 galaxies, the one-error boxes admit some spherical nonnegative excess for 119 galaxies. CamB at 0.41 kpc and D631-7 at 0.45 kpc exceed the upper speed with baryons alone. At three and five errors all 121 admit a profile, with a positive excess necessary in 118 and 113. These are deterministic intervals with fixed photometry and geometry. The error boxes carry no joint confidence level.

For NGC 3198 at 22.12 kpc the one-error lower speed is 151 km/s, with $v_b^2=5866.0632$ (km/s)². Even that single radius requires $f_{44.24}\ge7.06599\times10^{-8}$, rounding the displayed values. The complete 14-ring comparison gives $1.12377\times10^{-7}\le f_{44.08}\le1.42989\times10^{-7}$ and $F\ge6.48585\times10^{99}$ there. A separate [linear program](test_aperture.py) checks both interval edges at every one of those apertures. Even allowing this one comparison the full [Level 202 area budget](../../../../../../code/cosmology/level202_screen/discrete_spherical_refinement.py) gives $F\ge4.28299\times10^{89}$. The weaker bound multiplies the local one by $C_R/C_{202}$ with $C_{202}=20\cdot4^{202}\cdot1.6309682414/4$ nats. The level and cell area are supplied. This check assumes that the independent signs occupy at most this capacity. It does not need a local entropy bound or a horizon temperature.

The information limit compares a measured velocity requirement with a conditional model ceiling. It gives no positive source calibration. The specific ordinary charge contrast, the pressure and proper geometry, and the distribution of responses on these scales need to come from the same law to predict a curve before measuring motion or light.

## Reproduction

This is a retrospective calculation with the profile and its discrepancies known. It extends the [two-aperture mass survey](../../experiments/modular_monopole/README.md) to extended positive sources and tests the [guard scores](../active_profile/README.md) under a local capacity assumption distinct from [horizon pricing](../active_profile/HORIZON.md). The references are from repository tree `499753f980ea002f865d1d8f1faf2e5e997fd12e`. The [second clause of the static test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion) requires the law to supply the amount and profile. No grade or pin changes follow.

From the repository root run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_19.scale_inference.aperture --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_19/scale_inference
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_19/scale_inference/Aperture.lean
```
