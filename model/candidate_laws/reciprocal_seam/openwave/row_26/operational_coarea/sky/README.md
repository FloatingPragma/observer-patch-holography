# Does the measured optical weight fit in the observed sky?

**One patch at X = 22 carries over seven times its available share of a round sky.** This holds even if its neighbours give it every bit of their shared solid angle. The full-enrollment controls admit a round allocation. The comparison tests a proposed physical meaning for the short electric records on the same preparations where X and Y can weigh a change. It leaves open the reconstruction of the physical cut.

[Design and pilot](DESIGN.md) · [Results and source hashes](record.json) · [Replay](measure.py) · [Independent checks](test_sky.py) · [Finite bounds in Lean](Sky.lean)

## Which observers and signals?

Keep the [strict birth and common flash](../rotating_rim/return_area/LISTEN.md) at X and Y = 59 and 58 on Level 1, and 22 and 28 on Level 2. For each released layout and its fully enrolled surroundings, retain every accepted central enrollment. On separate copies each rim group circulates one signed electric unit around its face, repeats with opposite sign, and compares with a blank. The linear parked field step makes the difference independent of the initial electric background on that enrollment. The group sums oriented differences at launch and at 130 more appointments. Pool those records at X. These are simulated follow-ups on release 20261203-electric-seams-v1 with the declared field calendar. The slot order, seam incidence and enrollment are supplied. The complete corner labels include merged faces. No private clock of an isolated owner is read.

* The [short-return reader](../../../row_28/spectral_area/README.md) calibrates the diagonal coefficients from the first two comparisons. Apply its four positive windows separately to each face's contribution to the trace. The resulting weights $A_i$ add to the whole-chart reading. In terms of a calibrated normalized eigenvector $u_j$ with eigenvalue $z_j=1-\cos\phi_j$, face $i$ contributes $8\pi\binom{m+4}4 z_j^3(1-z_j)^m u_{ij}^2$ from that mode.
* Use the [dipole sky](../../../row_28/spectral_area/SKY.md) from the same calibration. Normalize the three lowest nonconstant components at each face to get a direction. Join the three incident directions at each owner by minor great-circle segments. All sixteen charts have winding magnitude one, with no reversed noncollapsed triangles. Read the triangle angles $\Omega_t$ in steradians. The two readers share a field and the initial calibration. Neither reading is chosen by fitting the other.

## A test without a preferred pixel division

Suppose these directions describe one physical observer's sky and each face is assigned some region inside the union of its incident triangles. Allow any measurable subdivision. Let $a_i=A_i/\sum A_j$ and $w_i=\sum_{t\ni i}\Omega_t/(4\pi)$. For a physical area element $dA=D_A(n)^2 d\Omega$ write $f=D_A^2/\langle D_A^2\rangle$ with unit sky mean. Then

$$
 \sup f \ \ge\ a_i/w_i .
$$

Any common area gain cancels. On a round cut $f=1$. To check roundness over all faces at once, let each triangle divide its share $\Omega_t/(4\pi)$ between its incident faces subject to each face accepting at most $a_i$. The minimum unmatched fraction is one minus the largest assigned sum. A complete allocation suffices for this subdivision test. The independent check recomputes angles from side lengths and uses integral flows rounded down in units of $10^{-8}$. The allocation error from this rounding is at most the sum of the face and owner counts times $10^{-8}$.

| X and surroundings | Largest single-face bound, range across masks and widths | Unmatched fraction |
|---|---:|---:|
| 59 released | 1.758–2.720 | 1.91–6.90% |
| 59 full | 0.363–0.649 | Below numerical tolerance |
| 22 released | 7.657–8.573 | 3.18–4.97% |
| 22 full | 0.509–0.614 | Below numerical tolerance |

The decisive five corners at 22 belong to owners **120, 184, 196, 256 and 276** in every accepted mask. With all three central contacts present and width 16, face 49 has share 0.00828348 but available angle fraction 0.00105106. Even replacing the electric weights by corner counts gives 0.00520833. These are tests of a local area identification. A filter reaching distant faces may measure a nonlocal response. A different physical sky or different angular support could also change the answer.

### How much anisotropy could be ordinary small-cut curvature?

On a small light cone cut at a common affine length $\ell$, normalize each null generator $k=u+n$ to the same frequency at the central observer, in units $c=1$. The transverse Jacobi matrix starts at zero with derivative the identity. Its equation $J''=-\mathcal R J$ gives $J=\ell I-\ell^3\mathcal R(0)/6+O(\ell^4)$, where the transverse tidal matrix has trace $\mathrm{Ric}(k,k)$. Thus $D_A^2=\det J=\ell^2-\ell^4\mathrm{Ric}(k,k)/6+O(\ell^5)$ before caustics. The normalized density through curvature order is quadratic on the sky. A small spatial geodesic sphere gives the same polynomial degree with spatial Ricci in place of the null contraction.

A nonnegative quadratic of mean one has maximum at most **four**. Put one vertex of a regular tetrahedron at the chosen direction. The four vertices have mean zero and second moment $I/3$, so their values sum to four. The bound is attained by $(1+3n\cdot n_0)^2/4$. More generally, if a nonnegative density differs from a mean-one quadratic by at most $\epsilon$ in every direction, its maximum is at most $4+4\epsilon$. The released comparison at 22 would need $\epsilon>0.91$ even on the least restrictive positive window and mask. With absolute errors $e_a,e_w$ in the measured fractions, replace the bound by $(a_i-e_a)/(w_i+e_w)$. [Lean](Sky.lean) checks the tetrahedron rule, concentration and support inequalities. The geometric correspondence and curvature expansion are separate. A highly structured cut, or an area difference taken after subtracting a structured background, need not obey the bound on the full positive density.

## What survives averaging?

The original Y work gives the fraction $p=(16W_Y-27)/245$ with Y absent. For any total reading the loss slope is $(225A_{\rm open}+31A_{B\rm\,absent}+31A_{C\rm\,absent})/287-A_{Y\rm\,absent}$. In the low to high stock contrast multiply by $4881178904/679230663551$. These changes arise from selection of the measured exits.

| Loss per unit $p$ | 16 | 32 | 64 | 128 |
|---|---:|---:|---:|---:|
| 59 released | 2.9780 | 2.5090 | 4.4637 | 0.8326 |
| 59 full | 3.7868 | 3.0196 | 5.3730 | 7.2751 |
| 22 released | 4.0193 | 2.0539 | 1.4510 | 1.7430 |
| 22 full | 3.7770 | 3.1879 | 3.2357 | 3.2934 |

All sixteen are positive. The signed adjacent-window estimator gives a negative slope at 22 released for widths 16 and 32 despite positive whole totals. Filter choice matters on these finite charts.

Even a calibrated total null loss needs a second reading. Write $t=\delta\mathrm{Ric}(u,u)$ and $s$ for the change of the spatial trace of the spacetime Ricci tensor. At common affine length the positive area loss is $D=(2\pi\ell^4/3)(t+s/3)$ to leading order. The [proper rest-ball formula](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1098-L1127) at fixed proper volume gives $P=(4\pi\ell^4/15)(t+s)/2$. Without using a gravitational field equation,

$$
 P=\frac35 D-\frac{4\pi\ell^4}{15}t+o(\ell^4).
$$

Adding $h g$ to the Ricci variation leaves all null contractions unchanged and shifts $P$ by $4\pi\ell^4h/15$. In a static reconstruction $t$ can come from the variation of the proper spatial lapse Laplacian divided by lapse, measured independently of focusing. At fixed $\ell$ the propagated error is bounded by $3e_D/5+4\pi\ell^4e_t/15$ plus the expansion and matching allowances. This would test the stationarity projection against an independently normalized entropy change. The common flash does not supply a common affine cutoff, an independent clock curvature or a proper stress calibration. The test leaves that projection and the released-probe prediction open.

## Replay

From RER with the sibling Collider checkout

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.sky
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/sky
python -B -m "$p.measure" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Sky.lean")
~~~
