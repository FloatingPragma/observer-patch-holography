# Can the charged records pay for a galaxy?

A neutral detector oriented by a field reading at home can give an inward acceleration that falls like the reciprocal of range on an ideal planar chart. Increasing the number of independent charged signs by a factor of four doubles the predicted response in the Gaussian limit. The size of this effect can be tested without using a rotation speed to set it.

For NGC 2685 the proposed population gives **1.47 km/s** for the extra component in quadrature. A point approximation to the stars and gas gives 67.94 km/s. Together they give 67.96 km/s. The outer hydrogen line gives **144 ± 10 km/s**. Even the 1.47 km/s term costs too much if the same visible mass pays both the horizon price and the full static field energy of new charges.

[Design](DESIGN.md) · [Calibration](calibration.py) · [Stationary fields](stationary.py) · [Scale calculation](forecast.py) · [Results](readings.json) · [Finite inequalities](StaticBudget.lean) · [Independent checks](test_population.py)

## Which field do the observers read?

Hold the contacts and stock charges fixed. In a stationary solution of c2 the divergence and curl readings obey $DE=q$ and $C^T E=0$. Here $D$ is the signed vertex incidence and $C$ the oriented face boundary. The connected graph has incidence rank $n-1$ by a spanning tree. The dual is connected, so $C$ has rank $f-1$ by the same argument. At a bridge the two sides cancel in one face. Euler's identity gives $e=(n-1)+(f-1)$ and $DC=0$. Thus every stationary field is a gradient. For neutral $q$, $E=D^T(DD^T)^+q$ is unique. It is also the least squared field at those charges by orthogonality. Stationarity selects the field on this sphere. It does not establish that a free oscillating field has settled.

On the Level 1 archive and its fully enrolled control select eight evenly indexed owners. Put one of the five single slots on each, with neutral uppers elsewhere. Select all **27,973** zero-total-charge assignments. At $n$ active sites with $k$ negative stocks there are $3k$ positive stocks, leaving $n-4k$ uppers. There are $\binom nk\binom{n-k}{3k}3^{3k}$ words with squared charge $12k$. Let $v$ be their weighted mean squared charge per site. Neutrality and exchangeability give off-diagonal covariance $-v/(n-1)$. For the eight active columns $G$ of the stationary field map, subtract each seam's mean coefficient to form $G_c$. The covariance $vnG_cG_c^T/(n-1)$ agrees with direct enumeration on all 11,025 archived and 14,400 full ordered seam pairs within $10^{-10}$. Applied to all 80 sites this gives mean squared field sums per owner 2.58223 and 1.65325 respectively. These are commissioned sources on release 20261203-electric-seams-v1. The replay checks the archive hashes and records the manifest digest.

## Release at a translated post

Use the [measured ten-owner position and impulse calibration](../../row_26/free_attraction/dipole/) with face spacing one. At home select the lower line with a uniform potential gradient in direction $u$. Keep this orientation. The post measures motion along the same two axes on a translated copy. For the traceless Hessian
$H=\left(\begin{smallmatrix}a&b\\b&-a\end{smallmatrix}\right)$
of the potential, write the calibrated initial acceleration as $L(u)(a,b)^T$. Two independent quadratics determine this matrix. The linear term has zero calibrated response for every tested direction.

Consider the [planar comparison with source-free detectors](../../row_19/active_profile/PLANAR.md). A point sign of charge magnitude three has potential gradient magnitude $3\mu/r$, $\mu=\sqrt3/(2\pi)$, at leading order. Put independent mean-zero signs of second moment $v_3$ per point at density $\rho$ per unit chart area. Write $D_0=2\pi\rho\mu^2 v_3$, $l=\log(L_{\rm out}/a_{\rm in})$. In the Gaussian comparison the home field has mean square $D_0 l$. At interior separations $a_{\rm in}\ll r\ll L_{\rm out}$, let $n,t$ be the outward and transverse unit vectors. Differentiating the isotropic gradient covariance and removing the contact term at the post gives

$$
 \langle H_{ij}(r) E_k(0)\rangle
 =-\frac{D_0}{2r}(n_i t_j+t_i n_j)t_k.
$$

Indeed, the gradient covariance up to a constant and cutoff corrections is $(D_0/2)[I\log(L_{\rm out}/r)-nn^T]$. Its trace follows from the annulus integral and its longitudinal and transverse parts follow by differentiating a radial potential covariance. The discarded trace term in its derivative is $-D_0\delta_{ij}n_k/(2r)$. Differentiating work while repopulating the detector aperture would double the contracted answer. An independent integration checks the punctured coefficient at four spacings.

Gaussian conditioning divides the tensor by the per-axis variance $D_0 l/2$. The mean home magnitude is $\sqrt{\pi D_0 l}/2$. Define $P$ as the average of $n^TL(u)(-\sin 2\theta,\cos 2\theta)^T(t\cdot u)$, where $\theta$ is the angle of $n$. Averaging over $\theta$ gives half of the mean radial point-source coefficient per unit $\mu$. The initial release therefore gives

$$
 r\langle a_{\rm in}\rangle=P\,\frac{\sqrt{\pi}}{2}\sqrt{D_0/l}.
$$

For 120 directions of the home field and 12 bearings, $P=0.0011648281$ with upper spectators, $0.0001062274$ with vacancies and $0.0005532275$ at half electrical rate with upper spectators. Using 60 home directions gives the same means within $10^{-11}$. The other line reverses the sign. The unread pair and ground preparation give zero mean. These calibrations use no galaxy data. The [finite tests](../../row_19/active_profile/PLANAR.md) also exhibit outward releases. The continuum calculation assumes a regular chart, isotropic statistics and retained orientation. A nonuniform or correlated population needs its own covariance.

## From counts to a speed

The [Level 202 capacity calculation](../../../../../../code/cosmology/level202_screen/discrete_spherical_refinement.py) supplies the conditional radius $R$ and owner count $N$. Use the full first-order horizon entropy decrease $2\pi R M c/\hbar$ to purchase balanced signs at $\log 2$ nats each, with positions free. Neglect the subextensive balance correction. Divide by $N$ and by $\sqrt3/4$ to obtain $\rho$. The cutoff comparison uses a planar disk of the same area and inner radius two. Its logarithmic range is 139.83. Other arms charge for placing signs in independent four-owner bins or give each active single five equal choices. The latter has asymptotic $v_3=12/5$. These are explicit hypotheses about which information costs the horizon entropy.

From [c2–c6](../../../SPEC.md#declared-construction) one face step per participating observer's recorded tick gives long-wave speed $c_s=h\sqrt{3/2}$, with $h=1/3$. Match the static electric phase $h/(2\kappa)=1/108$ to the release coefficient $b=1/18$ per exchange action. This gives $\tau=1/6$ action per tick if both count the same phase. Then $v_{\rm extra}^2/c^2=r\langle a_{\rm in}\rangle(\tau/c_s)^2$ on a circular, calibrated interpretation of the initial response. No sustained orbit of this apparatus has been demonstrated. Simply identifying the physical area per owner with the capacity pixel and the tick with Planck time would give speed $0.79231c$ for the chart waves. Matching all three standards requires additional physics. The separate one-action arm changes the phase convention.

| Outer hydrogen ring | Radius in kpc | Point baryons in km/s | With charged signs in km/s | Published speed in km/s |
| --- | ---: | ---: | ---: | ---: |
| NGC 2685 | 24.98 | 67.94 | 67.96 | 144 ± 10 |
| NGC 3838 | 16.80 | 68.48 | 68.49 | 159 ± 14 |
| NGC 6798 | 27.13 | 96.38 | 96.40 | 190 ± 8 |

The [archived orbit selection](../../../../../../code/cosmology/rar_deep_regime/outer_orbit_transfer/README.md) uses at least 80% enclosure, five effective radii and deep baryonic acceleration. All inventories use stellar mass-to-light ratio 0.8, the recorded gas mass and nominal distance and inclination. The speeds were public before the comparison. Their quoted errors omit systematic uncertainties in the mass and survey model. The signs give the same effective $v_{\rm extra}^4/(GM)=1.3272\times10^{-18}$ m/s² in all three cases. Even setting $l=1$ as a sensitivity check leaves all three deficient. The large-separation expansion itself needs a broad annulus.

## The static energy constraint

On a three-contact owner $q_i^2\le 3\sum_{e\sim i} E_e^2$. Across the whole sphere each seam enters twice. A balanced population of $k$ disjoint signs has squared stock charge $6k$ since positive tips contribute three and a negative hub contributes nine. Thus $\sum E_e^2\ge k$. Under the c4 phase and c6 Planck time identification, the added static field alone would cost at least $k/108$ Planck energies. The horizon purchase above costs at least **$8.69\times10^{59}$ times the available baryon energy** in that calibration. This ratio follows from $2\pi R/(108\ell_P\log2)$ and is independent of the chosen galaxy. The [finite inequalities](StaticBudget.lean) require nonnegative added cost, no compensating release and the same energy units.

There is a check that dispenses with Gaussian signs. On a smooth uniform chart the three incident projections have squared sum $|E|^2/2$ per owner, counting seams twice. If the mean static phase per owner fits a budget $B$ in Planck energies, the root mean square gradient is at most $2\sqrt{108 B}$. Along an empty harmonic ray the two Hessian inputs in axes aligned with the ray are the radial derivatives of the two gradient components. With a fixed linear detector the integral between radii $r$ and $2r$ therefore depends only on endpoint fields. Assume the same rms allowance at both endpoints and detector norm at most 0.003, above every tested orientation. Cauchy–Schwarz bounds the absolute integrated mean by twice the norm allowance times that rms. Divide by $\ln 2$ to bound the logarithmic mean of $r a_{\rm in}$. The resulting speed equivalents are below $1.5\times10^{-14}$ km/s on all three budgets. Local field concentration, a varying detector or a ray crossing charges needs a different bound.

**Scope.** Reorganizing existing correlations at fixed mean energy avoids this added-energy test. It still needs a rule for sign, spatial correlations and coupling. The [six-word test](../star_source/README.md) separates motion from a total energy reading. It also observes unchanged light transfer. Neither this electric response nor the failed normalization settles a source based on the independent [proper-area comparison](../modular_monopole/README.md).

## Replay

From the RER root run

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.experiments.screen_population.forecast --verify
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/experiments/screen_population
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/screen_population/StaticBudget.lean)
~~~
