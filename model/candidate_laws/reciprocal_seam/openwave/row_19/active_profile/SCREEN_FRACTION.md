# Can one missing optical cell set a galaxy's gravity?

Observer 57 can tell whether the selected patch contains one or two hexagons by comparing two marked pulses. Checking the load on the contact with observer 77 gives the same answer. Combining the two pulse readings gives a candidate pressure test. The observer in motion would have to measure **rates** with a specified directional response. The pulse calibration at rest leaves that choice open.

On one proposed continuation the predicted speeds at three outer rings are **145, 135 and 183 km/s**. The observations are $144\pm10$, $159\pm14$ and $190\pm8$ km/s. The second prediction is low by 1.71 quoted speed errors at the fixed photometric inputs. A pressureless reading gives 193, 178 and 240 km/s. No speed or shear sets the parameters. The data were already known when this comparison was devised.

[Pulse calculation](aperture_wedge.py) · [Pulse records](aperture-wedge.json) · [Area, work and galaxy calculation](screen_fraction.py) · [Forecasts](screen-fraction.json) · [Finite proofs](ScreenFraction.lean)

## Two readings of the same missing cell

Use the [optical aperture](../../row_26/operational_coarea/consensus_code/) on the complete Level 1 chart in release `20261203-electric-seams-v1`. The programs check the mounted manifest and local journal against their SHA-256 values, retained in both receipts. The intervention changes which two of three gateways participate at 59. It requires the first enrolled service to make a strict birth. The priorities are 57, 58 and 56. Place a double at 59, a vacancy at 57 and independently uniform sharp stocks at 58 and 56. The six outer witnesses carry neutral upper singles. The three choices of absent contact permit 7, 49 and 49 openings respectively. Uniform initial mask odds therefore give $p=7/105=1/15$ for an absent 59–57 contact after the herald.

At 57 read the three incident flux changes from 59, 77 and 54, recording zero on an absent contact. Use the same signed closed launch on all three preparations. Column $a$ comes from face 18 at launch. Column $b$ comes from face 22 after one free field step, multiplied by 18. Face 13 gives a held repeat of the second column. The replay uses exact fractions, verifies the launches coincide across masks and checks zero charge before and after the step. By linearity the step acts on the marked pulse after subtraction of a common blank.

| Missing peer of 59 | $a$ | $b$ | Magnitude of each two-row determinant | Area measured externally |
|---|---|---|---:|---:|
| 57 | $(0,-1,1)$ | $(0,0,0)$ | 0 | 1 |
| 58 | $(0,-1,1)$ | $(-1,1,0)$ | 1 | 2 |
| 56 | $(0,-1,1)$ | $(1,0,-1)$ | 1 | 2 |

The two-row determinant is $a_i b_j-b_i a_j$. Its absolute value gives the additional cell. The external calibration uses receivers 40–56 and 41–58. At 59 the pulse columns have rank at most one, since a source-free pulse entering over just two active contacts must exit the other way. The two incident faces on 59 always have total area three hexagons.

The [transfer check](held_wedge.py) repeats the comparison for all three vacancy priorities at 59 and the 22–9 aperture at Level 2. Choose the unique closed pilot passing through both spare seams of the receiving owner and the same signed launch on every mask. Reuse both independently selected remote launches per aperture. At 9 the pilot has different face numbers under different masks, yet the same list of signed seams. All [72 determinant checks](held-wedge.json) give the area recorded by the corresponding exterior meter. These are four apertures, three masks, two remote launches and three minors each. The readings share the same records within an aperture.

Independently, on each accepted opening including all strict birth branches, 57 remains vacant if its contact with 59 is closed and otherwise becomes a single. With $Y=(L_{57}-L_{77})^2$ and $L$ the measured load,

$$
Y=\mathbf1_{\text{59–57 absent}},\qquad A_{\rm selected}/a_{\rm hex}=2-Y .
$$

The 57–54 witness agrees. Holding even this one mean load price fixed forces zero mean area change for any reweighting of these openings. A proposed extra effect would have to identify the part omitted by an independent ordinary mass measurement. Adding the entire term to an ordinary mass model below tests the generous case in which it is all additional.

## What changes for a moving observer?

Let $K=\delta G_{00}$ and $P_{rr}=\delta G_{rr}$ be the rest and radial contractions in a static orthonormal frame of the same small proper region, after any matched visible and vacuum terms are removed. Two moving readers with velocities $\pm\beta$ have contractions $K_\pm$. The mixed component cancels in their mean. For $K\ne0$,

$$
w=\frac{P_{rr}}{K}
=\frac{(K_++K_-)/(2K)-\gamma^2}{\gamma^2-1},\qquad
\gamma^2=(1-\beta^2)^{-1}.
$$

Compare this value at two speeds. A common unchanged scalar gives $w=-1$. A cold source gives zero. Counting a conserved number current gives a mean factor $\gamma$, hence $w=-\gamma/(\gamma+1)$. Its slow-speed limit is $-1/2$, but it gives $-5/9$ and $-5/8$ at speeds $3/5$ and $4/5$. No one nonzero static stress fits those two current readings.

### A directional comparison that passes the tensor check

Develop the two-hop regular chart about 59 and take the direction from 59 to 57 as the proposed radial direction. At 57 the three incoming unit directions are $n=(1,0,0)$ and $m_\pm=(-1/2,\pm\sqrt3/2,0)$ in this frame. The third axis is a supplied extension of the planar chart. Suppose the beam on each seam gives both entries of a response row the same directional rate factor $D_i=\gamma(1+\boldsymbol\beta\cdot n_i)$ relative to a source-fixed pilot. The area determinant then gets the product $D_iD_j$. Average both overall propagation orientations and the two pairs involving $n$ equally. The common gain on the increment is

$$
\frac14\sum_{\epsilon=\pm1}\sum_{m=m_\pm}
\gamma^2(1+\epsilon\boldsymbol\beta\cdot n)
(1+\epsilon\boldsymbol\beta\cdot m)
=\gamma^2(1-\beta_r^2/2).
$$

It gives $w=-1/2$ and zero transverse stress to leading order, with no mixed component. The required radial ratios are $41/32$ and $17/9$ at speeds $3/5$ and $4/5$. The [numerical comparison](aperture-wedge.json) evaluates all three axes and 31 other bearings per speed under the stated gain hypothesis. These are predictions for moving readers. The rest experiment measured the two pulse columns.

The choice is unique **within a specific detector class**. Take a normalized linear combination of the three orientation-averaged determinant magnitudes and an invariant scalar, in one common radial frame and one common transverse plane. For a weak static profile with density proportional to $r^{-2}$ and constant radial stress ratio, conservation requires zero tangential pressures at leading order. The normal pressure then sets the scalar weight to zero. In-plane transverse pressure eliminates the $m_+,m_-$ pair. Absence of radial–transverse stress forces equal weights on the remaining two. This is `static_pair` in [Lean](ScreenFraction.lean). The unselected three-pair average instead has pressures $(-1/4,-1/4,0)$ in units of $K$. Products of exactly opposite null directions in three dimensions always give spatial trace $-K$, which is incompatible with $(-1/2,0,0)$. Allowing an independent cold component or differently tilted planes enlarges the class.

The [moving carrier comparison](../../row_26/free_attraction/doppler/) transmits each recorded seam sign and amplitude on a prescribed wave direction. At period 4,096, speeds 0.59981054 and 0.79942685 give gains 1.28105499 and 1.88633083. The [measured radial ratios](../../row_26/free_attraction/doppler/measurements.json) imply $w=-0.4998534$ and $-0.4994524$ on this transmission. The transverse ratios give $0.000548$ and $0.0002574$. The oblique comparison gives $-0.374528$ and $-0.374806$, close to the forecast $-\cos^2(30^\circ)/2=-0.375$.

The inference requires the **directional rate premise**. An amplitude comparison and division by a pilot with the same directional gain both give gains near one. Reversing launch signs differs from reversing propagation. A plane wave along the selected direction gives no direct electric signal on its parallel seam when the two bordering faces have equal phase. Turning the three carriers changes which pressure component appears radial. The clock and the reason to use this specific re-emission protocol and direction on the original aperture require independent identification. A changed ensemble of masks as the detector moves is an additional effect.

The [distinct-record comparison](JOINT_RATES.md) tests a further premise. The entropy derivative of the synchronized received messages must have the same gain as the measured area. A fresh conditional report on independent phase coincidences gives that gain. Repeated reports from the same source trials give a different one.

## From the selected area to a conditional mass

Let $u=2-p=29/15$, $x=\mathbb E Y=p+\delta$ and $a=a_{\rm hex}$. Suppose the selected area alone tiles a proper sphere surveyed at fixed proper volume. Its fractional deficit is $f=\delta/u$ when all tiles have the same mean bias. Taking both incident cells gives $f=0$ instead. Assume the same fraction over a spherical radial interval. In the [small static perturbation](../../experiments/modular_monopole/README.md#what-mass-do-the-observers-enclose), write $m(r)=G M(<r)/c^2$ for the mass length inferred spatially. The fixed-volume area formula for a spherical perturbation gives

$$
f(r)=\frac{2}{r^3}\int_0^r s\,m(s)\,ds,\qquad
\frac{m(r)}{r}=\frac{3f(r)+r f'(r)}{2}.
$$

This follows by integrating the first-order radial volume excess $4\pi\int s\,m(s)\,ds$ and moving the boundary to cancel it. Thus a constant deficit gives $b=m(r)/r=3\delta/(2u)$, including its sign. Neither the number of tiles nor their relation across radii was measured by the three masks. No detector in this experiment directly measured the required proper volume.

In a [static spherical continuation](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/HaloStress.lean) the added orbit coefficient is $(1+w)b$ to first order, in units of $c^2$. The exact scale-free formula for the isolated component is $v^2/c^2=(1+w)b/(1-2b)$. Conservation with $p_r=w\rho$ and $\rho r^2$ constant requires $p_t/\rho=(1+w)v^2/(2c^2)$ using the total speed, including any central component. At $w=-1/2$ this is $v^2/(4c^2)$, about $5.1\times10^{-8}$ to $9.3\times10^{-8}$ here. The planar leading-order response supplies zero tangential pressure. The higher-order correction is a prediction for a further measurement.

The weak light response averages the time and spatial metric terms, giving $(1+w/2)b$ for the corresponding lens coefficient over a scale-free line of sight. Hence twice the light coefficient minus the orbit coefficient must equal $b$. The two terms carry different pressure factors. Applying a square-root normalization to the orbital data alone would miss this test.

## What would set the amplitude?

### Three absolute calibrations disagree

The measured area **ratio** does not set the Planck area of a regular hexagon. The regular optical chart gives $a=3\sqrt3(c\tau)^2$ with a propagation tick $\tau$. The proposed ordinary gravitational calibration gives $a=4\ln7\,\ell_P^2$ from $\eta=\ln7/a=1/(4\ell_P^2)$. A third reading would use the [Level 202 area per owner](../../../../../../code/cosmology/level202_screen/discrete_spherical_refinement.py) literally, with two owners per full hexagon on the regular plane.

| Assignment | $a/\ell_P^2$ | Implied optical $\tau/t_P$ | $G_{\rm app}/G$ if $\eta=\ln7/a$ |
|---|---:|---:|---:|
| [Declared clock c6](../../../SPEC.md) and regular optical ruler | 5.1962 | 1 | 0.6676 |
| Ordinary gravitational calibration | 7.7836 | 1.224 | 1 |
| Two capacity pixels | 3.2619 | 0.792 | 0.4191 |

The forecasts below **change the optical clock** to the second assignment and retain the level-derived horizon radius separately. They require a correspondence between a physical optical tick and the committed-record clock, and between capacity pixels and the measured surface. The declared c6 tick by itself does not give this calibration.

As a separate check, the [Collider mode survey](https://github.com/muellerberndt/large-defect-collider/blob/1a06d089ea593c5766fc8b0a6a825542faca4f7b/science/sphere_light/NOTES.md#4-radius-and-cell-area) infers $1.63303\pm0.00039$ per owner in squared light ticks over 15 Level 8 seeds. Twice this is near the two-pixel assignment. That finite modal diagnostic on an irregular chart moves the area away from $4\ln7$ at the c6 clock. It supplies no proper-area transfer to the selected Level 1 patch.

### Which information is paid for?

Keep the two large mask sectors equally likely. Their distribution with the small sector is $(x,(1-x)/2,(1-x)/2)$. With the ordinary seven-letter calibration $\eta=\ln7/a$ the exact identity is

$$
\ln105-\big[H(\text{mask})+(2-x)\ln7\big]
= D_{\rm KL}(\operatorname{Bern}(x)\Vert\operatorname{Bern}(p)).
$$

The first term in brackets is Shannon entropy. The second is the mean log **capacity** of the exterior message. Reweighting masks after the herald while retaining uniform words within each sector makes this the full divergence to the uniform 105-word law. For a general reweighting the full divergence also charges unequal probabilities within sectors, and any asymmetry between the two large sectors. A prior on the two stocks independent of mask selection is a more restrictive intervention. In particular, among accepted trials with a vacancy at 58, all three masks are equally likely under that prior. The probability of that vacancy must then be $3x$. Ignoring this association can understate the full cost.

Use the same [calibrated horizon](HORIZON.md) of radius $R$ and ordinary mass length $m_b=GM_b/c^2$. In units $c=\hbar=1$, take $a=4G\ln7$ from the selected calibration and $N=4\pi R^2/(u a)$ independent tiles. Allocating the entire magnitude $2\pi R M_b$ of the static horizon area entropy decrement gives $d=2u\ln7\,m_b/R$ nats per tile. Charging this allowance for the **combined** entropy deficit above is a hypothesis distinct from charging it for the horizon area alone. Reusing a common bias in every radial survey is another hypothesis.

* **Mask divergence.** Uniform conditional words give local variance $V=p(1-p)=14/225$. At small $d$, $\delta=\pm\sqrt{2Vd}+O(d)$. The replay solves the two roots using the series through degree eight at $|\delta|<7\times10^{-7}$. There is no intrinsic sign choice. The positive branch maximizes the deficit to leading order. The negative branch would make the net circular speed squared negative on these three rings.
* **Signed entropy.** If the same allowance pays the area change itself, $\delta=d/\ln7$ and $b=3m_b/R$. This changes the point approximation to the first ring by less than 0.001 km/s. The positive mask-divergence branch requires $3.5\times10^5$ to $6.2\times10^5$ times more **signed** nats than this budget.
* **Direct energy.** For uniform conditional words the contact energy rises by $965/84$ exchange units per unit increase in $x$. Count the eight incident contacts once. Under $a=3\sqrt3(c\tau)^2$, assigning a phase $1/108$ per tick to each squared charge third and a price $1/18$ in the generator makes one exchange unit $\hbar/(6\tau)$. Paying for the positive mask shift directly would cost $1.8$ to $3.3\times10^{67}$ times the baryon rest energy. Paying only the available baryon energy has a negligible effect on these speeds. This compares regional prices under the declared time and area calibration. The cost of any exterior compensation calls for a separate accounting.
* **Fixed mean regional work.** Give every tangent of the accepted 105-word law the same small **full-word** divergence budget and require zero mean work change. Projecting $Y-p$ off the centred regional work $E-\bar E$ leaves variance $V=p(1-p)-\operatorname{Cov}(Y,E)^2/\operatorname{Var}(E)=192290959/3237058350$. Cauchy–Schwarz gives the maximal leading positive slope $\sqrt{2Vd}$, attained by that residual direction. The replay checks both moment constraints exactly. This optimal tilt changes the conditional stock law. Matching the 57–77 witness separately makes $V=0$.

The [finite scale proof](ScreenFraction.lean) gives the leading normalization

$$
b^2=\frac{m_b}{R}\frac{9V\ln7}{u},\qquad
a_{\rm spatial}=\frac{9V\ln7}{u}\frac{c^2}{R}.
$$

It is $3.02652\times10^{-10}$ m/s² for the positive mask branch and $2.88939\times10^{-10}$ m/s² at fixed regional mean energy. The squared speed scales as $(1+w)\sqrt{G M_b a_{\rm spatial}}$. The resulting acceleration scale in the **orbital** fourth-power law is $(1+w)^2 a_{\rm spatial}$. At $w=-1/2$ this is one quarter of the stated spatial value.

## Motion and light tested separately

Use the same [three outer rings](../../experiments/screen_population/README.md), stellar mass factor 0.8, catalogue distance and gas masses. Treat ordinary baryons as centrally concentrated at these radii. The table shows km/s.

| Ring | Observed | Ordinary point | Mask, cold | Mask, paired rates | Fixed mean work, cold | Fixed mean work, paired rates |
|---|---:|---:|---:|---:|---:|---:|
| NGC 2685 | $144\pm10$ | 67.94 | 193.47 | 145.00 | 191.52 | 143.69 |
| NGC 3838 | $159\pm14$ | 68.48 | 178.37 | 135.10 | 176.61 | 133.94 |
| NGC 6798 | $190\pm8$ | 96.38 | 240.42 | 183.15 | 238.10 | 181.63 |

A diagnostic inverts the three observations on the unconstrained positive branch. Their central values require $w=-0.509,-0.241,-0.447$ respectively. At one quoted speed error the common lower limit is $-0.398$ and the common upper limit $-0.418$, so no constant pressure ratio reaches all three boxes at those fixed inputs. This is not a joint statistical exclusion. Stellar masses, gas forces, distances, inclination and environment can change the result. The inverted readings set none of the forecasts.

For weak lensing use the [same six isolated bins and covariance](HORIZON.md#a-discrimination-on-isolated-shear) per sample. For point baryon acceleration $g_b$ the scale-free prediction is $4G\Delta\Sigma=4g_b/\pi+(1+w/2)\sqrt{a_{\rm spatial}g_b}$. Only the excess term takes the pressure factor. This assumes the radial profile extends over the part of the line of sight contributing to the shear. Finite edges would change the projection.

| Sample | Observed weighted mean | Cold mask | Paired mask | Paired squared covariance distance, bin centres | Best possible with arbitrary weights within bins |
|---|---:|---:|---:|---:|---:|
| KiDS-bright | $17.30\pm0.69$ | 23.75 | 18.17 | 33.65 | 7.69 |
| GAMA | $22.73\pm2.99$ | 23.52 | 17.99 | 12.33 | 7.13 |

Weighted means are solar masses per square parsec. Errors propagate the published statistical covariance. The last column permits every bin mean to range freely between its endpoint predictions. Those weights were not measured in this calculation. The two samples share imaging. The relatively close KiDS weighted mean conceals disagreement across individual nominal bins.

**What would complete this route?** The observers would need an independent reason to assign the selected fraction to a fixed-volume survey at each radius, an actual selection of the signed bias and cost under the source preparation, the moving rate comparison and the same gravitational calibration for material motion and light. The existing finite pulse and stock comparisons fix the local area reading. They do not yet identify an additional gravitating mass.
