# Do entropy, pressure and light agree on one stationary source?

**The two spatial estimates agree closely on how the enclosed work grows. The optical response has a different radial profile.** For example, comparing the groups at cuts 20 and 24 gives 1.93563 from their joint entropy response and 1.94281 from the independently calibrated phase work window. The seam momentum records also give positive radial pressure on this chart. An optical interpretation using that pressure and a common area coefficient misses at least one of two tested annuli by over 21%. No pull or optical datum sets the work normalization.

[Regional replay](regional.py) · [Entropies](entropy.json) · [Work and light](survey.py) · [Results](survey.json) · [Independent checks](test_cuts.py) · [Scalar proofs](Standing.lean)

## Whose observations enter?

Use the [standing radiation preparation](../../../../../../../../../../row_27/phase_source/stationary/radiation/standing/NOTE.md) and the [same two-count optical response](../../../../../../../../../../row_27/phase_source/stationary/radiation/optical_mass/NOTE.md) as the point-pilot test. The period is 1024. A at the centre reads unit excess magnetic variance on occupied preparations. On separate copies interior owners compare electric differences and fluxes, the owners at the rim compare momentum currents, and stations on radial lines compare charged-loop responses. Use one free step per paired c3 record on their continuing c6 clocks. Heat, clock time and spatial volume are not supplied by a computer step. These calculations concern commissioned preparations and ideal ensemble readings. No archive enters.

The source is the prescribed sum of 192 Gaussian mode pairs. Each profile averages 768 directions at common stiffness. Keep the hexagonal cutoff 448, including the uniform magnetic compensation outside it. Stationarity inside holds only over the specified record horizon. Within the margin the Gaussian pairs rotate independently. The law of every observed field history is unchanged by a common shift of its ages that stays within that margin.

With probability $\rho$ prepare that entire ensemble and otherwise the blank. Hide the choice. Take the derivative at $\rho=0$. **Keep source occupancy distinct from encounter probability.** The optical calculation permits a single engagement, enabled with probability $p$ on either preparation and drawn from $N=395313152$ site and count pairs. The response per encounter density $p/N$ is a mixed derivative at zero density and zero occupancy. Since a fixed occupied branch is used, the contrast of means is linear in $\rho$. The single-draw coefficient per $p$ is smaller by $N$. No loop is booked on the entropy or pressure copies.

## A disk whose net magnetic flux varies

Use the [disk algebra and phase convention](../../../../NOTE.md). Let $X,Y$ be the blank covariances of orbit means of corrected electric streams and orbit sums of fluxes. The six rotations and reflections preserve the angular quadrature. Each displacement is invariant, so only this block changes. For stiffness $\lambda$, angular profile $\phi$, spectral probability $w$ and orbit size $n_i$, the displacement columns at the reference count are
$$
 Q_i=\sqrt{\frac w\kappa\left(\frac1\lambda-\frac1{36}\right)}\phi_i,\qquad
 P_i=n_i\sqrt{w/\kappa}\,\phi_i,\qquad \kappa=18 .
$$
These are independent quadratures. Write $e$ for the all-ones row and $v=eYe^\top$. The full chart has zero net flux, but the disk does not. In particular the entropy slope of the commuting total flux is $\|eP\|^2/(2v)$. The conditional flux displacement is
$$
 g=S\left(P-\frac{Ye^\top}{v}\,eP\right),
$$
where $S$ drops the reference orbit. This correction follows by differentiating the Schur complement of the total-flux variance. Omitting the measured label or merely deleting its last component gives a different instrument.

Let $U,V$ be the conditional canonical blank covariances and $q$ the differences of the $Q$ rows against the reference orbit. With the disk Gibbs function $D$, the total slope is
$$
 \sigma_R=\frac{\|eP\|^2}{2v}+
 \operatorname{tr}\!\left[D(UV)(qq^\top V+Ugg^\top)\right].
$$
This is the derivative of the entropy of the hidden mixture. The blank modular expectation is quadratic, so adding Gaussian noise of covariance proportional to $\rho$ has the same derivative, although the two preparations differ at nonzero occupancy. A test differentiates that Gaussian entropy directly on every face of a smaller chart at a later count, without orbit reduction. The high precision calculation uses Arb for the blank and modular contraction with double precision inputs for the prepared modes. Its precision checks cover arithmetic on these supplied inputs.

## How much spatial volume would the two readings predict?

Label the cut by the blank radius $R=\sqrt{n\sqrt3/(2\pi)}$ for $n$ faces. With the [static shell interpretation](../NOTE.md), $F_R=2\delta V_R-R\delta A_R$. At fixed **areal** radius $\delta A_R=0$, so $F_R/2$ is the proper volume change there. The stationary entropy identification $\eta F_R=R\sigma_R$ and a separately calibrated first-law energy density would predict respectively
$$
 \eta\delta V_R^{\,S}=\frac{R\sigma_R}{2},\qquad
 \eta\delta V_R^{\,W}=\frac{\pi}{2c}\sum_i(R^2-r_i^2)_+W_i,\qquad c=1/\sqrt6 .
$$
$W_i$ is the work per paired comparison at a face. These are two predictions conditional on the chart-to-volume correspondence. The comparison does not measure a proper volume directly. Positive volume excess at fixed boundary area corresponds to an area deficit when returning to fixed volume.

| Cut | Flux-label slope | Total slope | $\eta\delta V^{\,S}$ | $\eta\delta V^{\,W}$ using phase work |
|---:|---:|---:|---:|---:|
| 8 | 0.62079 | 27.42921 | 111.785 | 119.001 |
| 12 | 0.69574 | 61.80463 | 368.915 | 379.474 |
| 16 | 0.65727 | 113.27248 | 907.318 | 922.592 |
| 20 | 0.61406 | 178.89329 | 1793.833 | 1814.769 |
| 24 | 0.60063 | 256.64367 | 3074.932 | 3100.620 |
| 32 | 0.57096 | 457.53929 | 7303.205 | 7342.115 |

The whole preparation costs **35.92372397** in conserved quadratic work and **36.19011592** in phase work. In the Fourier sum both include every endpoint, the cutoff discontinuity and the flux compensation. The [phase calibration](../../../../SUPPORT.md) multiplies each whole-chart mode by $f=\theta/\sin\theta$, with $\theta=2\arcsin(\sqrt\lambda/6)$. The local window first uses the same half-edge allocation as the standing work ledger. For the phase window multiply the contributions of the interior standing modes by $f$ at their respective stiffness. This is the smooth interior continuation. It is accurate here because even a path of 300 graph steps from the largest tested disk stays within the preparation. Lower powers of $H$ therefore give exactly the full-wave profile there. In the series of $f(H/36)$ every coefficient is at most one and $\|H/36\|\le1/4$. The remaining operator norm is at most $4^{-300}(4/3)$ on the finite completion. On each continued plane wave the corresponding scalar tail is bounded the same way. This estimate concerns the initial energy comparison. It is unnecessary to evolve the cutoff for the long pilot record.

## A separate check on radial pressure

At each face take the [outgoing traction](../../stress/NOTE.md) $T_{ij}$ built from the seam currents. Stationarity gives $\sum_j\langle T_{ij}\rangle=0$. Summing the moment of that equation over any disk gives
$$
 \sum_{i\ {\rm inside},j\ {\rm outside}} x_{ij}\cdot\langle T_{ij}\rangle
 =\sum_{i\ {\rm inside}}\frac12\sum_j(x_j-x_i)\cdot\langle T_{ij}\rangle
$$
with midpoint $x_{ij}$. This is a momentum comparison on the chart. In each mode the magnetic variance uses $\phi^2$ and the uncorrected stream variance uses $\phi^2/\lambda$, in units of $w/\kappa$. Substitute these in the traction before summing. The tests also sum the actual crossing vectors for both quadratures of a standing wave. [Lean](Standing.lean) checks the edge cancellations. For the phase comparison apply the same mode factor as for work. The occupied rim has no silent collar. A self-balanced tension added on its seams could change this moment while leaving the momentum balance unchanged. The test specifies which seam readings are used. Conservation alone does not identify them with the normal stress in the spatial shell law.

For any annulus $a,b$ use the same radial averaging weight $2R/(b^2-a^2)$ for every quantity. This counts a face with weight $(b^2-r_i^2)/(b^2-a^2)$ clipped to $[0,1]$. Denote the weighted first moment by $P$ in phase units and the weighted disk reading by $Q=c(b\sigma_b-a\sigma_a)/[\pi(b^2-a^2)]$. Only about 5.8% of the full phase work is enclosed at cut 24, and 7.8% at cut 32. It would be incorrect to apply an empty exterior template to this region.

## The local optical comparison on the same background

For each radial position evaluate the [point-pilot susceptibility](../../../../../../../../../../row_27/phase_source/stationary/radiation/optical_mass/NOTE.md#a-separate-local-ruler) using the same standing variance $v$, blank one-turn visibility $V$, $h=1/3$ and $w=2$ turns. The candidate isotropic change of optical slowness per unit encounter density is
$$
 f(r)=\frac{w^2V^{w^2}}{4h\kappa}
 \left[1-\exp(-w^2v(r)/(2\kappa^2))\right].
$$
The two-count pulse fixes the local coefficient at chart sites. For the comparison here continue the profiles by their defining cosines between sites. Interpreting a point response as the local limit of ray transport requires scale separation, the same response along the flight and calibrated light and clock records. The finite aperture test in the point-pilot experiment still shows filter dependence.

To first order set the optical circumference radius to $U=r(1+f)$ and radial optical increment to $d\lambda=(1+f)dr$. Then $O/(8\pi)=-r^2f'/2$ in the notation of the [joint optical test](../NOTE.md). Its annular average per unit encounter density is
$$
 \mu_{\rm opt}
 =\frac{a^3 f(a)-b^3 f(b)+3\int_a^b r^2 f(r)\,dr}{b^2-a^2}.
$$
The replay uses 24 quadrature nodes on the horizontal ray. It records a ray rotated by 30 degrees, a one-turn control and the result of omitting the flux label from entropy. A separate integration uses only actual horizontal face centres and a piecewise linear interpolation of the two-count slowness between neighbouring sites. On cuts 16–20 and 24–32 it gives $0.000289632$ and $0.000292215$. The 21% incompatibility below persists for this second interpolation. The tests check the local calibration against the two-count receipts at radii 32 and 48 and differentiate the interpolated slowness independently.

| Cuts | Disk $Q$ | Local work | Phase work | Phase rim $P$ | $10^6\mu_{\rm opt}$ |
|---|---:|---:|---:|---:|---:|
| 8–12 | 0.87835 | 0.88383 | 0.88977 | 0.87236 | 454.07 |
| 12–16 | 1.22611 | 1.22861 | 1.23685 | 1.20113 | 267.15 |
| 16–20 | 1.58298 | 1.58247 | 1.59309 | 1.54238 | 289.37 |
| 20–24 | 1.93563 | 1.92986 | 1.94281 | 1.87897 | 292.64 |
| 24–32 | 2.46992 | 2.46113 | 2.47765 | 2.39400 | 292.07 |

## A normalization test that can fail

If the same spatial identification and pressure conversion apply, the angular mean shell law gives $M/(8\pi)=Q/(4\eta c)$ and $Y/(8\pi)=(Q+P)/(4\eta c)$, with $Y=-8\pi R^2\bar a$. Here $M$ and $Y$ denote annular averages in these equations. The optical comparison requires $2O=M+Y$. Thus for the coefficient per unit appointment probability the required normalization would be
$$
 \eta_{\rm required}=\frac{N(Q+P/2)}{4c\,\mu_{\rm opt}} .
$$
On cuts 16–20 and 24–32 this gives $1.9694\times10^{12}$ and $3.0393\times10^{12}$, respectively. Dropping pressure gives $1.3243\times10^{12}$ and $2.0471\times10^{12}$. These are compatibility checks of slopes. No choice is adopted as the physical area coefficient. In particular a response made smaller by scheduling fewer encounters cannot fix a universal gravitational coupling.

Allow any single positive multiplier $k$ and any nonnegative common rim weight $\beta$. Write $x_i=Q_i/\mu_i$, $y_i=P_i/\mu_i$ on the same two bands. If $k$ reproduces both $x_i+\beta y_i$ with relative error at most $e$, it must lie between $(1-e)(x_2+\beta y_2)$ and $(1+e)(x_1+\beta y_1)$. Consequently
$$
 e\ge\min\left(\frac{x_2-x_1}{x_2+x_1},\frac{y_2-y_1}{y_2+y_1}\right).
$$
The two fractions are 0.21442 and 0.21192. Replacing the entropy score by the independently weighted phase work gives 0.21287 in the first fraction. This rules out a common normalization to 21% accuracy for these inputs. The bound concerns the discrepancy between computed profiles. Independent measurement, interpolation or transfer uncertainties must be added before applying it to other instruments.

A second test uses only the static comparison $Y=2O-M$. From cuts 20–24 to 24–32 the optical mean falls slightly and the spatial score increases. With any common positive conversion of each column the inferred $Y$ therefore decreases. A constant inverse-square coefficient cannot produce this exact pair of central estimates. The small optical difference is sensitive to calibration. [Lean](Standing.lean) verifies the scalar implications, separately from numerical and geometric assumptions.

This pattern has a straightforward source in the measurements. Standing waves have equal inward and outward components and occupy the region of the pilot itself. Their slowly varying magnetic variance falls approximately as $1/r$. The local charged loop responds to that variance. The spatial survey adds the work of all the illuminated rings, whose number of faces grows with radius. A flat optical mass estimate therefore need not mean constant enclosed work. No pressure-free vacuum, common proper-volume survey or independently responding proper clock follows from the local susceptibility. A decisive next comparison would measure radial thickness and angular circumference on matching observers independently of the charged-loop readout.

From RER with the disk dependencies run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.optical.standing
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell/optical/standing
python3 -B -W error -m "$m.regional" --verify
python3 -B -W error -m "$m.survey" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Standing.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~

The regional replay uses 245 decimal digits for the blank calculations and takes several minutes. The survey can use the stored entropy receipt independently.
