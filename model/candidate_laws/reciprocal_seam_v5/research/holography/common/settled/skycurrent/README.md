# Where is the reference set for the exchange measurement?

**2a · Observation.** On v5 fork 204, four turns of a second signal let an observer measure the signed exchange contrast without preparing an opposite pilot. Put the turns before the common filters and the contrast stays fixed. Put them after the filters and one count and one exchange frequency determine the contrast for that direction. At the same reference aperture the two procedures agree. Under the negative Z filter the readings in units of $k=\pi/4$ are $-9/32$ and $-9/512$.

**2b · Consequence.** The first procedure carries the launch reference with the comparison. The second defines a unique additive tensor on pairs under the rest calibration and rotation symmetry below. Those choices have different implications even for the sign of a fixed-volume response. The calculation separates the two candidate sources on registered records. Identifying either with physical stress requires a comparison with moving clocks, a common proper volume and a measured energy calibration.

[Plan](PLAN.md) · [Pilot experiment](current.py) · [Three-axis inverse](axial.py) · [Counts and calibration](receipt.json) · [Independent checks](test_current.py)

## One pair, one price, two orders

Use the [registered World fork](../sky/METRIC.md), job `20261216-v5-r13952-02`, Level 202 shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The receipt checks the [opening](../returns/sites.json) and its digest. Add 1600534000 to D,B,A,C,H,J,U = 782,777,730,731,728,776,729. The archive supplies the sites, fields and one sharp placement. The experiments use fresh simulated continuations.

Prepare the [spare at U](../sky/report.py) before the trial. Keep the first failure among its four steps. Its first-attempt success is $s=0.9995831155$ to the digits shown. Use the ordinary matched primary with AC frequency $q=1/2$. A BD placement gives a blank. On AC, prepare the first signal and deliver it to DB. Bring U to C for the pilot. Each signal uses a sharp Z launch or its one-visit Y turn. Both signals are present during the experiment. The [two-signal filters](../skyboost/README.md#two-incident-signals) use the AC and DB rails with two vacant helpers. After filtering, interleave corresponding rails and read both signs of the [disjoint exposure](../skysource/README.md). The two odd outcomes together are the conserved $2k$ line. Use that line's price after subtracting the common electric term. Each visit is a local booked comparison. A physical duration per exposure is unspecified.

Apply one of $I,X,Y,Z$ to the AC pilot, with matched amplitude modulus $1/2$ on success. Each turn uses checked single-link visits. The [word convention](../skyboost/README.md#exact-filters) and exact words in the receipt specify every vacancy check. Two checked attenuations on each rail give $I/2$ or $Z/2$ up to phase. A swap also gives $X/2$ or $Y/2$. Switch only the placement of this operation relative to the common filters.

Write $K$ for the accepted filter, $d=|\det K|$ and $K^\dagger K/d=\gamma I+w\cdot\sigma$. The direction $n=(\gamma,w)$ has $n^t g n=1$ for $g=\operatorname{diag}(1,-1,-1,-1)$. This is the negative of the OPH metric convention. The algebra below holds for every nonsingular complex two by two filter after gain correction. Finite implementation here covers the ten slower words.

Let $p_a$ be the frequency per **initial** opportunity of the middle line with pilot turn $a$. Form the signed score
$$
 \frac{W}{k}=\frac{3p_I-p_X-p_Y-p_Z}{s d^2/4}.
$$
This is the $2k$ price times the difference of $p_I$ and $(p_X+p_Y+p_Z-p_I)/2$, divided by the measured efficiencies. The second quantity is a signed combination. No operation on an unknown pilot reverses all its signs.

For the proof use $C_{ij}$ for $q$ times the symmetrized mean of the two signs on axes $i,j$ at entrance, with axis 0 always one. Different questions use fresh copies. For independent identical preparations of mean $u$, $C=qjj^t$ with $j=(1,u)$. Let $B$ and $P$ be the unrotated double-pass and middle-line probabilities per **ready** primary. On the logical pair the middle effect is $P_-=(I-\sum_i\sigma_i\otimes\sigma_i)/4$, with $i=X,Y,Z$. Thus
$$
 4P/d^2=g:C,\qquad B/d^2=n^t C n.
$$
The first equality follows since the common filter multiplies the antisymmetric amplitude by its determinant. For the second, expand the two pass effects.

The four pilot conjugates of $P_-$ add to the identity. If they act **before** the common filters, the determinant applies to each rotated preparation. If they act **after**, their sum counts the double pass of the original pair. This gives
$$
 W_{\rm carried}/k=g:C-C_{00},\qquad
 W_{\rm local}(n)/k=(4P-B)/d^2=g:C-n^t C n.
$$
In particular one ordinary attempt can score $+3$ on the middle line, $-1$ on either other successful line and zero on every miss. This gives the local reading after gain correction. The four rotated exposures independently test this assignment. These signed statistics are distinct from the full nonnegative generator price.

## What is unique?

Consider additive readings of the unnormalized successful pair record, zero on all losses, invariant under common output rotations. Assume the reading is fixed across preparations and depends only on observable pair probabilities. Require zero on the independent unpolarized product at rest and $-k$ on an equal pure pole at rest, per admitted pair. The [signed comparison](../skysource/README.md) and the pole controls verify both calibrations at the generator level. One could equivalently calibrate the second value on any one nonzero equal-product radius using $-k|u|^2$.

A bounded additive reading on mixtures extends to a linear functional of the pair's measured Pauli coefficients. Common half turns kill all terms except $I$ and the three like-axis products. Common quarter turns equate their coefficients. The two calibrations fix the effect as $k(4P_--I)$. This proves uniqueness in the specified class using only finite rotations. It also proves that the three transverse rotations in the signed middle-line test are necessary if the only other setting is the unturned middle test and no pass count is available. Each rotated middle effect has rank one. The complement of the unturned line has rank three.

With this local rule the tensor in the entrance coordinates is
$$
 T=k\big[(g:C)g-C\big],\qquad W_{\rm local}(n)=n^tTn .
$$
The normalized filter acts on the four coefficients by a real matrix $L$ preserving $g$, since $\det(x_0 I+x\cdot\sigma)=x_0^2-|x|^2$. Therefore $C'=LCL^t$, $T'=LTL^t$ and $n=L^t e_0$. A carried reference covector transforms as $b'=L^{-t}b$. Consequently $k(g:C-b^t C b)$ **is** covariant with that reference. For $b=e_0$ and equal independent launches it gives the scalar $-kq|u|^2$ throughout the survey. Assigning this scalar to every unit normal gives $W_{\rm carried}g$. It uses the extra reference. The optical change of coordinates cannot select between these two instruments.

**Composition.** Pooling independent primary records adds their unnormalized pair tensors exactly. Preparing a pilot afresh from the pooled single-rail frequencies is another operation. Pooling equal weights of the two aligned Z poles gives score $-k$ per admitted pair at rest. Independently drawing both rails from their pooled marginal gives zero. This also excludes an additive law of one unlabelled primary alone with these two calibrations.

**Fixed volume.** For independent identical launches $C=qjj^t$, any variation $\delta C$ has rank at most two. A variation $\delta T$ proportional to $g$ requires $\delta C$ proportional to $g$, forcing $\delta C=0$. Since $C_{00}=q>0$ this implies $\delta q=0$ and $\delta u=0$. Thus a nonzero vacuum variation cannot come from this particular local rule on that family. The result does not exclude the transported reading or a change of pair correlations.

At $q=1/2$, $u=3e_z/4$ the [fixed-volume calibration](../sky/balls.py) gives $dz/dp=0.620840905$ for $p=1-q$. The test independently solves the volume equation on both sides of the reference. Slopes below are derivatives of the exact response functions. The sampled values use the same incident signals at the reference.

| Setting | Exact carried / k | Sample | Exact local / k | Sample | Local slope / k |
|---|---:|---:|---:|---:|---:|
| Rest | −9/32 | −0.28110 | −9/32 | −0.28112 | 0.096869 |
| X+ | −9/32 | −0.27960 | −9/16 | −0.56214 | 0.659369 |
| Z+ | −9/32 | −0.28172 | −729/512 | −1.42262 | 1.538070 |
| Z− | −9/32 | −0.28207 | −9/512 | −0.01679 | −0.110353 |

The carried slope is 0.096869 in all ten settings. The [fixed receiver's entropy derivative](../sky/TANGENT.md) agrees at rest after multiplication by $\ln 2$. No moving observer clock or independent proof of a common proper cut is used.

## Three axial filters predict a mixed pass

For interchangeable inputs ten rates suffice to determine all ten entries of $C$. For an ordered pair the same questions require randomly exchanging the input roles to measure the symmetrized coefficients. The calibration uses $C_{00}$ and the three unfiltered pilot plus rates $(C_{00}+C_{0j})/2$. With positive axial filters $i=X,Y,Z$ measure the three double-pass rates $B_i$. These determine $C_{ii}$ since $B_i/d_i^2=n_i^t C n_i$. For $ij=XY,XZ,YZ$, ask for a first helper hit on the surviving pilot. Map $j+$ to A, exchange A and C, visit CH once and read H. Since $K_i^\dagger\sigma_j K_i=d_i\sigma_j$ for these perpendicular axes, the hit rate obeys
$$
 4 H_{ij}/d_i^2=B_i/d_i^2+\gamma_i C_{0j}+w_i C_{ij},
$$
with $w_i=3/4$ the positive axial component. These three records give the mixed entries. This is an exact rational inverse. Ten scalar linear rates are minimal on an unrestricted symmetric pair law with unknown incidence, whose positive interior has ten independent coefficients. Fewer can suffice under a product promise or fixed admission.

**Control with hidden launch labels.** In order Y+, Y−, Z+, Z− take marginal weights $(1,1,13,1)/16$. Begin with the product table. Add or subtract $\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)/256$ in both off-diagonal two by two blocks. The resulting nonnegative tables have identical marginals. They differ only in $C_{yz}=C_{zy}$ by $1/64$ at this admission. The controlled label is private to the preparer.

The two preparations agree on the unturned single signals, the unturned middle line for every frame, and every ordinary axial filter failure and terminal exchange sign. In the rotated test, separate helper failures can distinguish them even when their sum agrees. The Y+ filter's Z tap gives $643/8192$ versus $637/8192$ per ready primary. The **withheld** YZ double pass gives $289/65536$ versus $287/65536$. The ten calibration rates predict raw frequencies 0.00440807 and 0.00437719 including spare failures. Separate held banks give 0.00440915 and 0.00437902.

## Budgets, uncertainty and replay

The [receipt](receipt.json) has four turn banks per order and setting, each with $2^{26}$ simulated initial attempts. Rows count the four setup failures, BD blank, four possible failure stages in chronological order, then the four terminal sign pairs. For the 80 middle frequencies use Bernstein radii $\sqrt{2p(1-p)L/N}+2L/(3N)$ for the predicted raw probabilities with $L=\ln(160\cdot10^7)$. The simultaneous failure bound is $10^{-7}$. The largest propagated score bound is $0.080k$, below $0.009k$ for each Z setting.

Each axial and held bank uses $2^{32}$ simulated attempts aggregated by multinomial sampling. The rows count the four setup failures, BD blank, all other misses, then the chosen event. The prediction weights have Euclidean norm 0.042659 rounded up. Hoeffding's bound on the weighted sum of independent banks gives errors below $2.5\times10^{-6}$ for both predictions. The held pass probability is at most $q\|K_{YZ}\|^4<0.0066$. Bernstein's bound gives errors below $10^{-5}$ for both held frequencies. Combined failure probability is below $10^{-11}$. All uncertainties concern simulated trials with fixed apparatus.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skycurrent
.venv/bin/python -B -W error -m "$m.current"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "${m//.//}"
~~~
