# Can the actual motion of a colour supply the scalar signal?

**2a · Measurements and fields.** L and R prepare matched copies with a single colour free to cross each selected link for one comparison. On fresh copies they count transfers and compare the first electric readings. These two numbers predict a later signed scalar reading with no charge measurement during its evolution. All twelve simulated comparisons agree within \(4.34\,10^{-8}\) at allowance \(2.10\,10^{-7}\). Replacing the transfer by a half probability, moving the charge instantaneously or dropping its residence each fails.

**2b · Shared motion.** The [two timed groups](seam_drive.md) can use these releases for both input profiles. The proof below preserves **all resolved ordered moments** and hence the two signs of the limiting energy-centre velocity in the prescribed scalar experiment. The grid test below checks one surface leg. The preparation, free reference, clocks, matching of records and measurement windows of the regular construction are supplied. The test establishes no unique cosmological geometry or identity between the material centre and the energy centre.

[Proof, N.145](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=350) · [Signs](wick_release_signs.json) · [Reader](wick_release.py) · [Results](wick_release.json) · [Independent checks](test_wick_release.py) · [Finite algebra](WickRelease.lean)

## Which law and which event?

The comparison to [one released colour](wick_motion.md) uses Level 202, `level202-r3000`, release `20261203-electric-seams-v1`, seed 2026120202 and manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The generator checks that manifest and the digest of the earlier [signs](wick_motion_signs.json). At the earlier PK input variance 18 the formula below gives .4997280067904 against .4997280067854 in the first occupancy record. The new measurements are simulated follow-ups on the regular continuation, with a different incoming variance. They do not count such grids or repeated releases in the archive.

Use the [joint split action](../../openwave/joint_field/ACTION.md) on the regular trivalent planar network with unit areas, its c5 Gaussian free field and calibrated complete-mode comparisons. The [initial tree specification](../../SPEC.md) alone would give zero curl on true bridges, hence zero signal by this route. The split continuation, simultaneous matching and stocks held elsewhere are assumptions. The active factor is the charged exchange with its actual field-dependent price. There is no strict write, no picked terminal branch, and no phase applied to orient a prepared wave.

At one site hold a lower of charge −3. Put a colour of charge +1 at each neighbour. Set the electric mean to the outward difference of a potential −1 at the lower, zero elsewhere. This satisfies Gauss and gives zero curl. Mean flux is zero. One colour faces a vacant site across an outward bond of mean zero. Allow that pair one visit, then park it. Reflect the placement for the opposite orientation. The other stocks remain held throughout. Vacancies and singles suffice. Exchange preserves inventory and changes the two outward divergences by their respective charge changes. The magnetic shear is divergence free. A switched release supplies control work. No invariant total energy across switching is used.

## From a charge comparison to a scalar reading

Write \(C\) for edge by face incidence, \(M=C^\mathsf{T}C\) for the nonconstant face symbol, \(h=1/3,\ \kappa=18,\ \chi=h/(2\kappa)=1/108,\ g=\pi/4\). Set \(\nu^2=M(1-M/36),\ \cos\theta=1-M/18\). The transferred sector translates the active electric coordinate by \(s=\pm1\) before the magnetic shear. A transfer also changes the conditional distribution of the incoming reading. Use translated sector coordinates in which a transferred word has electric entry \(F+s\) and the original word has \(F\). Removing the common price and phase gives
\[
 H=\begin{pmatrix}0&-g\\-g&2d\end{pmatrix},\qquad
 d=\chi(1+2sF)/2,\quad w^2=g^2+d^2.
\]
Let \(N(u)=e^{iuH}|1\rangle\langle1|e^{-iuH}\), \(N=N(1)\) and \(T=\int_0^1N(u)du\). The residence \(T\) enters the integrated flux equation. It is never measured along a path. On the incoming word, the diagonal entries of these two matrices are
\[
 p=g^2\sin^2w/w^2,\qquad t=g^2(1-\sin(2w)/(2w))/(2w^2).
\]
Average using the incoming field. Its free covariance is \(\Sigma=9C\nu^{-1}C^\mathsf{T}\), with norm at most \(18\sqrt3\) since \(M\le9\). The marginal is centred, so both orientations give the same \(\bar p,\bar t\). The regular diagonal variance has a finite limit by the Fourier integral. The limiting transfer probability is positive because the marginal density is positive near zero.

Different disjoint exchange matrices in a matching act on separate stocks and depend on commuting electric inputs. In their common incoming coordinates a comparison gives
\[
 \Phi^+=\Phi-hC^\mathsf{T}(E+\sum_i s_i T_i e_i),\qquad
 E^+=E+\sum_i s_i N_i e_i+hC\Phi^+ ,
\]
where \(e_i\) is the active link vector. Indeed at intermediate fraction \(u\) the electric increment is \(s_iN_i(u)\). In particular the signed first electric mean on the active bond is \(\bar p-2\bar t/9\) since \((CC^\mathsf{T})_{ii}=2\). Separate terminal occupancy and electric pilots therefore recover both means.

For dual endpoints \(X,X+ae\), take \(Q=G a^{3/2}\widehat{M^{-1}C^\mathsf{T}E}\), with an unnormalized Fourier sum and \(G=\sqrt{c_0v_0/\kappa}\), \(c_0=\sqrt{3/2}\), \(v_0=\sqrt3/2\). At \(j\ge1\) writes after launch the additional reading, as an operator on the common input, is
\[
 G a^{3/2}\frac{e^{-ipX}(1-e^{-ia p\cdot e})}{M}
 s\left[N\cos(j\theta)+(N-2T)\tan(\theta/2)\sin(j\theta)\right].
\]
The two initial multipliers apart from sign are the extrapolated \(N\) and the actual \(N-MT/9\). Subsequent shears have trace \(2\cos\theta\). [Lean](WickRelease.lean) verifies the recurrence for every write, charge accounting, pilot inversion and transfer second-moment algebra. It does not formalize the analytic limit.

## Why the two-group limit holds

At fixed smooth leg resolution the leading coefficient is \(O(\sqrt a)\) per attempt. The tangent term costs an additional factor \(a\) since the ratio of the dipole to \(\sqrt M\) is bounded. The leading \(1/|p|\) bound is locally integrable in two dimensions. Thus fewer than order \(a^{-1/2}\) bounded one-visit releases cannot give a fixed nonzero mean on one such patch. To reach the [prescribed cosine profiles](seam_drive.md), round the two signed density components in units \(\bar p\sqrt a\), with the same spatial truncation, resolution and subsequent removal of cutoffs.

1. **Correlations within a matching.** First evaluate each matching at its free input. Given the commuting electric values, different terminal indicators are independent. They are correlated after averaging. Duhamel differentiation gives \(\|\partial_F^j N\|,\|\partial_F^j T\|\le(4\chi)^j\). For the leading weighted sum, total variance is bounded by
   \[
    \left(1/4+\|\Sigma\|(4\chi)^2\right)\sum_i b_i^2=O(\sqrt a).
   \]
   The first term bounds the conditional variances. For the second whiten the Gaussian and expand the conditional mean in normalized Hermite polynomials. Its squared gradient integral weights each nonconstant squared coefficient by its degree, hence bounds its variance. For the two groups use the triangle inequality on the input vector.

2. **Actual later inputs.** The electric change arriving from the earlier group has matrices \(A,B\) acting on signed \(N,T\). On transverse modes they have multipliers \(\cos(j\theta)+u,-2u\) with \(u=\tan(\theta/2)\sin(j\theta)\). On the orthogonal complement they are \(1,0\). Both norms are uniformly bounded. In each cell of side \(a^{1/8}\) reserve separated possible slots by orientation and group. Each needs at most \(O(1+a^{-1/4})\) placements among order \(a^{-7/4}\) slots. Place the earlier group first. Choose later slots \(b\) of least \(W_b=\sum_{i\text{ early}}(|A_{bi}|^2+|B_{bi}|^2)\) in each cell and orientation. These are free response coefficients fixed before releasing anything. The selected fraction is \(O(a^{3/2})\). The unrestricted sum of \(W_b\) is \(O(a^{-1/2})\) by the column bounds, so the selected sum is \(O(a)\). Cauchy–Schwarz on \(O(a^{-1})\) pairs gives \(\sum_{b,i}(|A_{bi}|+|B_{bi}|)=O(1)\). A bounded perturbation of the input changes the contact unitary by at most \(2\chi\) times its norm by Duhamel. Consequently replacing actual later inputs by free ones changes the weighted later correction by \(O(\sqrt a)\) in operator norm, even without commutation. This placement survives rounding because moving within a cell has vanishing weak cost.

3. **Ordered readings.** A free resolved scalar leg \(Y\) has scalar commutator of order \(a^{3/2}\) with each free incoming \(F_i\), from the factor \(G a^{3/2}\) and bounded \(|1-e^{ik\cdot e}|/\nu\) in their contraction. Each \(j\)-fold commutator with free legs of a summed correction is \(O(a^{3j/2})\) for \(j\ge1\). For the early contacts use the derivative bound. For later inputs use the absolute row bounds in step 2 and then iterated differentiation of the unitary. Equivalently conjugate each contact by the free Weyl translations before differentiating. Move free legs left in each ordered product. The commutator errors vanish by bounded vacuum moments. Each centred correction at the right tends to zero in mean square by steps 1 and 2, with the other corrections uniformly bounded. Thus the ordered limits are those of the vacuum plus the prescribed mean. Take smooth leg resolution before forming the limiting Wick comparisons. Then the two delay inversion, independent patch limit and polarization of [the original construction](seam_drive.md) give both normal signs with the same apparatus.

## What the withheld readings test

Use a periodic triangular grid of side \(n=32m^2\) in lattice units, physical side \(S=4\pi/\sqrt3\), spacing \(a=S/n\). The selected dual bonds run from \((x,8i)\) to \((x+1,8i)\), \(0\le i<4m\). First use \(x=0\), then \(x=n/2\). L and R compare matched release and detector marks on their own calibrated records, with spacing \(ac_0/3\). Use the nearest marks to delay .5 and readout 1.75 after the second release. The delay plus two is less than \(n/2\), so the later inputs receive no earlier change by the one-step local recurrence. Their vacuum correlations remain.

The held detector is \(\operatorname{Im}(e^{i\pi/n}Q_{1,0})\). At this mode \(M=8\sin^2(\pi/n)\), so each first-row transfer has factor \(K=G a^{3/2}/(4\sin(\pi/n))\). The opposite row has factor \(-K\). For opposite increments the terms add. Test equal increments and deletion of the first group separately. The first treatment tends to
\[
 \frac{G S^{3/2}\bar p_\infty}{\pi\sqrt{32}}\,[\cos(1.75)+\cos(2.25)].
\]
Using the finest marginal gives −.10760355. These placements test a nonvanishing Fourier component. They are separate from the arbitrary smooth profiles of the existence proof.

| Side | Predicted opposite | Observed opposite | Largest error across three | Displacement variance |
| ---: | ---: | ---: | ---: | ---: |
| 32 | −.102318024 | −.102318041 | 2.62e−8 | .00185524 |
| 128 | −.109801000 | −.109801014 | 1.94e−8 | .00100424 |
| 512 | −.107829223 | −.107829232 | 1.49e−8 | .00047738 |
| 2048 | −.107590289 | −.107590287 | 4.34e−8 | .00023768 |

At side 2048 the equal and late-only readings are −.06008379 and −.02375322. In the main arm, forcing \(\bar p=1/2\) at the measured residence misses by over \(2.2\,10^{-5}\) on all grids. Forcing \(T=N\) or \(T=0\) misses by over .00012 on all grids.

The Collider generator integrates both crossing and return amplitudes over the ordered dwell simplex. The crossing density is \(igJ_0(2z)\) at \(z=g\sqrt{u(1-u)}\). The return density is \(-g^2(1-u)J_1(2z)/z\) plus the zero-hop atom. Both pay the common and relative prices. This follows by summing the alternating hop series. The generator propagates actual endpoint changes and each later price displacement. The reader uses only local signs to predict the held readings. Independent checks integrate the two-level matrix directly, propagate the curl in real space and sum every covariance pair on the small grid.

**Noise.** For a real multiplier \(A N+B T\), set \(f=A p+B t\). Its single-site variance is the marginal variance of \(f\) plus the mean squared modulus of \(A N_{10}+B T_{10}\), where
\[
 N_{10}=ig\sin(2w)/(2w)-dp/g,\qquad T_{10}=ip/(2g)-dt/g .
\]
Distinct-site covariances are those of the diagonal functions in the joint Gaussian because the two groups are separated through activation. The reader Fourier transforms the same and opposite row covariances including the delay and signs. The free variance is \(G^2a^3 n^2\kappa/(4\nu)>11.39\). The mixed contribution uses the real contraction of the free leg with each signed input times \(\mathbb E[sF f]/\mathbb E[F^2]\), with the two orders included. Its absolute size is below \(6\,10^{-7}\). The small displacement variance does not remove the free fluctuations.

**Precision.** Each setting is an idealized binomial simulation with \(2^{70}\) repetitions, generated in blocks. Occupancy is a direct binary event. For a field observable \(X\) use a randomized sign with conditional mean \(\operatorname{clip}(X/B,-1,1)\), \(B=64\) locally and 512 on the held leg. The generator approximates these probabilities by the unclipped mean divided by the scale and rounds the resulting probabilities to 13 decimals. The error in the mean from clipping is below \(8\,10^{-19}\). To see this, write \(X=Y+D\) with free Gaussian variance \(V\) and \(\|\mathrm{ad}_Y^j D\|\le L\delta^j\). Use \(L=1+2/9,\ \delta=4\chi\,12\) locally, or the sum of the absolute coefficients and \(\delta=4\chi\,18MK/\nu\) on the held test. Move free powers to the right in \(X^r\). Starting with \(a_{00}=1\), the coefficient at \(Y^j\) is bounded by
\[
 a_{r+1,j}=a_{r,j-1}+[L+(r-j)\delta]a_{r,j}.
\]
Indeed each of the \(r-j\) bounded factors can receive the next commutator. Thus the error is at most \((\sum_j a_{r,j}\sqrt{(2j-1)!!V^j})^2/B^{2r-1}\) at \(r=12\). A sign tolerance \(4\,10^{-10}\) gives a joint Hoeffding bound below \(7\,10^{-40}\) for the 28 settings plus the PK count under ideal independent sampling including rounding. The bound concerns sampling only. Floating point integrations are checked independently, without an interval certificate. No archived detector precision of this size is asserted.

## Replay

From the research repository with the manifest mounted for generation, run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/wick_release_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.wick_release
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_wick_release.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/WickRelease.lean")
```

The reader and tests use stored counts. The Collider and research receipts share SHA-256 `7a4f58e31e364862724b9afb96165ca4d6b08be277cd0570341ab1952a3d26a1`.
