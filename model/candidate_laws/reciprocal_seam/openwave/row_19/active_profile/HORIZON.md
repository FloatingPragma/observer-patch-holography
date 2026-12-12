# Does the horizon fix the strength of one cut?

The calibrated horizon fixes an entropy loss per unit of added ordinary mass. It does not fix how local receivers turn a sign error into a signed mass. Directly pricing the guard detector at the horizon rate gives too little weak lensing under the assumptions below.

[Finite implications](HorizonScale.lean) · [Calculation](horizon.py) · [Horizon and shear receipt](horizon.json) · [Observer records](README.md)

## Two observers and one mass

The [vacuum paper](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L260) and the [horizon ledger](../../../../../../cosmology/oph_black_hole_information_ledger.tex#L343) give the horizon entropy decrement $2\pi R M$ at first order in an ordinary mass $M$ on the specified de Sitter branch. Here $\hbar=c=1$, $R$ is the vacuum horizon radius and $G=1/(4\eta)$. Indeed, varying $1-2GM/x-x^2/R^2=0$ at $x=R,M=0$ gives $\delta x=-G\,\delta M$. Differentiating $4\pi\eta x^2$ gives the stated loss. The [Level 202 calibration](../../../../../../code/cosmology/level202_screen/discrete_spherical_refinement.py) gives $R=1.67379\times10^{26}$ m and $a_{\rm dS}=c^2/R=5.36957\times10^{-10}$ m/s². The level, proper area and horizon identification are supplied.

A local observer surveying a proper ball of radius $r$ reads a different first variation. Under the [ordinary diamond comparison](../../experiments/modular_monopole/README.md), a compact positive deposit $M$ inside gives

$$
j=2\pi\int\frac{r^2-d^2}{2r}\,dM\le \pi r M.
$$

Thus $j/|\delta S_{\rm horizon}|\le r/(2R)$. The local and horizon charges cannot have the same magnitude on a subhorizon ball under these two leading-order laws. Their measured relation must specify both apertures. A negative horizon entropy change alone supplies no local positive pressure or attraction. The [finite horizon split](../../../../../../Lean/Thermodynamics/HorizonThermalitySurface.lean) also requires a physical clock and energy identification.

## A generous thermal test

Consider a distinct proposal. Assign a horizon cost to the independent signs that feed one radial comparison. This uses the horizon as a reservoir. It does not identify the two entropy changes above. Make the following testable assumptions.

1. The independent scores at a cut, each charged $h$ nats, fit into the decrement of the ordinary source, $Nh\le 2\pi R M$. Give each cut this entire allowance. The de Sitter entropy bound alone does not supply this accounting for the score ensemble. [Bousso's entropy bound](https://arxiv.org/abs/hep-th/0012052)
2. One fair binary comparison selects a signed change with the measured [class-balanced variance](README.md) $V=1/264$ in bits squared. Its score obeys $|u|\le1$. Give its entire first variation the horizon mass price $1/(2\pi R)$ per nat. The resulting mass amplitude $m$ has $(2\pi R)^2 m^2\le (\ln 2)^2 N V$. This grants optimal alignment and neglects cancellation. It does not infer excitation from an observed orientation.
3. The independent radial spacing $d=1/n$ is sufficient to resolve a fair bit in a proper ball of radius at most $d$ with capacity $\eta A$. Thus $4\pi\eta d^2\ge\ln 2$. This is a resolution hypothesis. Stationarity under an area variation does not establish it. Through radius $r$ at most $nr$ cuts contribute.
4. For the lens test only, take an isolated compact baryonic source, a spherical nonnegative extra density and negligible slip in the weak metric. Add the cut contributions to the enclosed mass. The assumptions concern the optical exterior. We apply none to disks.

It follows that

$$
\frac{m^2}{M}\le\frac{(\ln2)^2 V}{2\pi R h},\qquad
\frac{G M_x(<r)^2}{r^2 M}\le \frac{G n^2 m^2}{M}\le
\frac{a_{\rm dS}\,\ln2\,V}{2h}.
$$

Here $m$ can be a common upper bound on all per-cut magnitudes. This bounds a range of profiles. No radial shape was fitted. The [per-cut dictionary](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/PerCutCollarComposition.lean) gives equality at the first radial step only for the fully aligned linear count with the stated mass scaling.

* With one bit charged per input, the upper acceleration is $a_{\rm dS}/528=1.017\times10^{-12}$ m/s².
* The calibrated score has probabilities $(1,31,1)/33$ on $(-1/4,0,1/4)$. Charging its Shannon entropy of 0.27064 nats raises the bound to $2.605\times10^{-12}$ m/s².
* Supply the positions of every active score for free and charge only each fair sign. Then $h=(2/33)\ln 2=16V\ln 2$ and the ceiling rises to $a_{\rm dS}/32=1.678\times10^{-11}$ m/s².

All three estimates use the same $\eta$ for the ordinary coupling and resolution. The absolute sign and saturation remain undetermined. For example, a charge-independent random reversal of the binary verdict continuously changes its signed response without changing any of the entropies or length standards used here.

## A discrimination on isolated shear

Use the six bins wholly above the isolation floor in each [Brouwer et al.](https://arxiv.org/abs/2106.11677) stack. The measured quantity is the excess surface density $\Delta\Sigma$. An interior positive shell contributes its mass divided by $\pi r^2$. An exterior shell in the same units contributes $-(1-u)^2/(2u)$ where $u$ is the cosine of the polar cap angle. Giving the entire enclosed mass its maximal contribution and dropping the exterior therefore bounds every allowed profile,

$$
4G\Delta\Sigma \le \frac{4}{\pi}\left(b+\sqrt{a_{\max} b}\right),
\qquad b=GM/r^2.
$$

This is a shear inequality. It does not equate the measured shear to orbital acceleration. We use upper acceleration bin edges, increase every compact mass by 0.2 dex and keep the original memberships. The [positive weights](../../../../../../code/cosmology/rar_deep_regime/finite_halo/measure.py) use inverse diagonal variance and the errors propagate the published covariance. The public [data archive](https://kids.strw.leidenuniv.nl/sci_data/brouwer2021_rar.tar) reproduces the pinned tangential and cross readings and covariance in the [lensing receipt](../../../../../../code/cosmology/rar_deep_regime/receipts/lensing_profile.json).

Even granting free positions, the KiDS-bright mean is at most **12.412** against $17.300\pm0.694$ measured. The GAMA mean is at most **12.270** against $22.726\pm2.990$. Units are solar masses per square parsec. Both samples use KiDS imaging. These are statistical errors on a conditional comparison. Systematic corrections, non-spherical components, pressure effects or a different observer channel need their own calculation.

At the means lowered by two statistical errors, keeping all other assumptions, the allowed variance would need to increase by factors of at least **1.87** and **2.17** even when positions are free. An equivalent check is whether the area needed to read a fair bit can extend beyond a single radial spacing. The required radii are at least 1.37 and 1.47 times that spacing. With the measured lossless score entropy they are 3.47 and 3.74. A source identifying the physical calibration can test these alternatives directly. The comparison excludes the simultaneous assumptions on this domain. It does not select a replacement transfer.
