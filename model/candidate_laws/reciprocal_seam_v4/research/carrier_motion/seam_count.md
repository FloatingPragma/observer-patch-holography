# A three-dimensional motion from eight local readings

**2a · Measurements and effective fields.** On each of 21 matched preparations, L and R separately predict how often a specified detector will put a single count on one side of a dividing plane. Each home uses eight signed means of the regular surface field. All 504 simulated contrasts agree within .0000356. Reversing the fourth-power sign breaks 123 predictions at L and 128 at R.

**2b · Shared positions and velocities.** Compare the two inferred motions after converting local axes, clock leads and origins using the [earlier flight survey](seam_ranges.md). Through age five the largest centre disagreement is .000144 or less and the velocity disagreement is below .000032. The centre is the mean location conditional on a single localized count. Fresh copies at successive marks give the motion. The apparatus supplies the width, the common fiducial at L, phase references, matched launches, counters and axis conventions. No global clock or individual particle path is read.

[Proof, N.146](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=352) · [Local signs](seam_home_signs.json) · [Local inference](seam_home.py) · [Predictions](seam_home.json) · [Counts](seam_count_source.json) · [Count inference](seam_count.py) · [Comparison](seam_count.json) · [Finite algebra](SeamCount.lean)

## What each home reads

The [regular construction](seam_drive.md) admits a coherent displacement of the limiting Gaussian scalar. The [charged release](wick_release.md) supplies its two input profiles given the stated timing, matching and placement controls. In units of one width and unit scalar speed, choose four orthonormal modes with amplitude

\[
 F(k)=2e^{-E}(a+\sqrt{2}\,b\cdot k),\quad E=|k|,\quad
 d\mu=d^3k/(4\pi E),\qquad |a|^2+|b|^2=1 .
\]

The coefficients are hidden. The wave from [the signed surface map](plane_motion.md) is \(u=2a/S+4i\sqrt2\,b\cdot r/S^2\), with \(S=(1+it)^2+|r|^2\). The square and fourth mean on the plane read \(2\operatorname{Re}u\) and \(2\operatorname{Re}\partial_z u\). Both quadratures of the two powers follow by real polynomial polarization of the two leg phases. Tangential differences supply the first two derivatives. The normal derivative uses the fourth power. The mode limit removes smooth cutoffs.

At each of two local marks read the square at home and one step along each of two surface axes. Read the fourth at home. Use Cauchy time smoothing of width 1/4, replacing 1 in \(S\) by 5/4. In L's units the two ages are (0, 1/2) at L and (2, 7/2) at R. R records three extra units of 1/128 on its own clock. It locates L at (13/4, 0, 0) and reverses its first axis in the comparison. The inference uses each home's measured intervals for these conversions.

The [sign generator](seam_home_signs.py) integrates the individual planar legs. The frequencies satisfy \(2p-1=\exp(-V/128)\sin(m/8)\) with variance \(V=4,32\) respectively. The wave coefficients bound \(|m|<5\), fixing the branch. The eight real equations on the real and imaginary parts of \(a,b\) have inverse infinity norms below 1.524 and 31.538 at the two homes. Dropping the fourth gives rank six and loses both real components along the normal.

## What the independent counter measures

On the four-mode span integrate the quadratic form

\[
 (|\partial_t u|^2+|\nabla u|^2)\,d^3r/(8\pi^2)
\]

on each side of \(n\cdot r=0\) for a unit direction \(n\). The sum of the two effects is \(\mathrm{diag}(1/2,1,1,1)\) by Plancherel. Assign the complement to one unlocated channel. The three stacked positive square roots give an isometry. Extending to a unitary with empty input ports gives three groups of modes. For a coherent input their counts are independent Poisson variables whose means are the three quadratic forms and sum to one. Each localized single-count probability is its mean divided by \(e\). Retain the zero, one unlocated and multiple outcomes in the ledger. The [count generator](seam_count_source.py) integrates derivatives directly in space. It uses no trajectory estimates.

Apply \(i\nabla_k\) to the derivative amplitudes proportional to \((1,k/E)F e^{-itE}\) in Lebesgue measure. Real envelope derivatives give zero in the real part. Spherical averaging and division by the hit fraction give

\[
 \text{centre}=x+tv,\qquad v-ix=\frac{\sqrt2\,\bar a b}{1+|b|^2}.
\]

The ratio \(|b|/|a|\) between zero and \(1/\sqrt2\) covers radii up to 1/2 in six real dimensions. The launch offset and velocity can vary independently near zero. Different amplitudes can yield the same motion at different efficiencies.

## A second reconstruction from counts alone

Parity leaves only the matrix element from the constant to the dipole along the test normal in the difference of the two effects. In units \(1/(\sqrt2\pi)\) write it \(R+iI\). The dipole wave equals \(-i\sqrt2\,\partial_n(2/S)\). At zero the integral gives \(R=0,I=2\). The flux through the plane gives \(R'=8\int_{1-t^2}^\infty(y^2+4t^2)^{-2}\,dy>0\) and \(I'=-tR'\). Hence

\[
 \frac{p_+-p_-}{p_++p_-}=\frac2\pi n\cdot(Ix+Rv),\quad
 I=\frac1{1+t^2}+\frac{\arctan t}{t},\quad
 R=\frac{3t^2+1}{2t(1+t^2)}+\frac{(3t^2-1)\arctan t}{2t^2}.
\]

One age cannot separate the two vectors. At zero, two preparations with opposite normal velocity have identical first locations and hit rates. Two ages per axis give invertible systems. L uses (0, 1), R uses (1/2, 3/2). The determinants are 1.44719 and .97969. The 252 oblique comparisons held until ages three and five agree within .00001224. These counts form a subset of the 504 withheld from the local-sign reconstruction. [Lean](SeamCount.lean) checks the common gain cancellation, two-time algebra, one-time ambiguity, amplitude inequality and change of origin.

## Error budget and controls

- A plus frequency error of \(6\,10^{-7}\) costs at most \(1.6\,10^{-5}\) in the mean. For \(|\Delta S|\le d<|S|\), the inverse error is bounded by \(d/(|S|(|S|-d))\). Apply the product rule to differences of the inverse square. The reader adds each row's range and timing cost before applying the absolute inverse matrix. For coefficient norm errors \(h,j\), the motion error is bounded by \(\sqrt2(h+j+hj)+(2j+j^2)/2\), using \(1+|b|^2\ge1\) and \(|v-ix|\le1/2\). The resulting per-vector allowances are .000125 at L and .003256 at R.
- Each count bin has allowance \(\epsilon=4\,10^{-6}\). The measured localized fraction \(H>.183\) gives contrast error at most \(2\epsilon/H\) by subtracting the true contrast times the denominator. The clock error at most .0000055 costs at most .000011 since the contrast derivative has magnitude below two. Indeed \(R'\le3\) through age one and \(R'\le(1+\pi/2)/t^3\) thereafter. The largest propagated allowance for a contrast predicted from signs is .006301.
- Sixteen number phases per group distinguish counts modulo sixteen. Aliasing requires at least sixteen total counts and costs at most \(1/16!\) by the factorial moment. The simulation assumes \(2^{40}\) trials per count setting and \(2^{46}\) per sign setting. For these ideal independent trials the sum of the two-sided Hoeffding bounds over 2,520 count bins and 336 sign bins is below \(4\,10^{-12}\). This concerns sampling only. [Count checks](test_seam_count.py) repeat the quadrature at higher order and compare the exact probabilities. [Local checks](test_seam_home.py) compare the two kernels, open the shuffled key after inference and reverse the fourth sign.

The comparison uses a regular limiting field, prepared copies and extended counters. The signed means use only local surface positions at each home with temporal smearing. Showing that a particular archived excitation supplies this preparation and that the same observers can perform the comparisons on the irregular sphere requires a separate identification.
