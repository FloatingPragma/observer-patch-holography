# Can observers weigh the pentagon before releasing a probe?

**Yes, for the c5 optical energy.** On the complete, fully enrolled Level 4 sphere the field comparisons give a positive excess of **0.15941 to 0.15975** per pentagon in action-normalized units. On an independent cone with five wedges and a wall at shell 48, the excess is 0.160815. The energy comes from two local variance readings with no test body present. An additional comparison changes the number of wedges. The initial attraction and the field energy then change by different factors.

[Procedure](measure.py) · [Receipts](energy.json) · [Independent checks](test_energy.py) · [Finite identities](VacuumEnergy.lean) · [Material release](../cone/)

## Which energy do the observers measure?

Use the same complete wiring and all offered contacts as the [six-site releases](../cone/measure.py), with neutral upper singles everywhere, no charged tag and no compensators. At Level 4 the five observers at face 0 are 0, 256, 512, 768 and 1024. At Level 3 they are 0, 64, 128, 192 and 256. Around each face $f$ record the raw flux $\Phi_f=A_f B_f$ and, on separate copies, the signed sum $J_f$ of seam fields around the face. Use the [declared c2 face areas and step, c4 action and c5 vacuum](../../../../SPEC.md). The [release](../../../../RUNS.md) supplies the wiring. These are commissioned instrument simulations, with the archive and manifest hashes in the receipt.

For $h=1/3$ and $\kappa=18$, use

$$
 e_f=\frac{\langle\Phi_f^2\rangle-h^2\langle J_f^2\rangle/4}{\kappa A_f}.
$$

Write $M=A^{-1/2}C^T C A^{-1/2}$ on the oriented incidence $C$. At eigenvalue $\lambda>0$ put $\omega^2=\lambda(1-h^2\lambda/4)$. In action-normalized variables the coordinate and centered momentum variances are $X=1/(2\omega)$ and $P=\omega/2$. The curl variance is $\lambda^2 X$. Raw momentum adds the shear $h\lambda/2$ times the coordinate, giving variance $P+h^2\lambda^2X/4$. The subtraction above cancels this term. The remaining $P$ also equals the full conserved energy of that mode. Consequently $e_f$ is the diagonal of $\sqrt{M(1-M/36)}/2$ and $\sum e_f$ is the [c5 field quadratic](../../free_attraction/cuts/VACUUM.md) divided by $2\kappa$. This local assignment uses the specified vacuum with no excitation of the central mode.

## Subtract a flat patch of the same wave area

Use the regular triangular wave energy density $\rho$ per unit hexagon and sum $e_f-\rho A_f$. For the whole sphere divide by twelve. Around face 0 take all faces through half the nearest pentagon separation in the face graph, including that shell. The table gives predictions for this subtraction.

| Sphere | Core alone | Through outer shell | Whole sphere per tip | Whole sphere with equal-area periodic reference |
|---|---:|---:|---:|---:|
| Level 3 | 0.178279 | 0.158997 at 4 | 0.158773 | 0.162963 |
| Level 4 | 0.178323 | 0.159984 at 8 | 0.159592 | 0.161685 |

For the last column take the periodic $2k$ by $5k$ grid at $k=2^{\rm level}$. For the other columns approximate the plane by a periodic $2048$ by $2048$ grid. Its mean is 1.0699771660028. The upward error is below $1.23\times10^{-7}$ by the winding bound below.

The receipt also simulates sample second moments from the exact Gaussian law on $2^{48}$ virtual copies per reading, using a scaled chi-square draw. At $t=\ln(2\cdot8192/0.01)$ the relative error bound $2\sqrt{t/N}+2t/N$ holds jointly with at least 99% probability over the 6,408 banks. The intervals add errors before subtraction and include the plane bound. They address counting and reference errors under the chosen model. The separate checks use a covariance matrix square root and an unprojected cone graph.

**Plane bound.** Let $W$ be one step of the uniform triangular walk. Then $M=6(I-W)$ and $\omega^2=5(I-P)$ with $P=(4W+W^2)/5$. In $\sqrt{1-z}=1-\sum_{j\ge1}b_j z^j$ all $b_j>0$ and their sum is one. A torus return includes windings, lowering the energy. Up to step $L=n^2/256$, the chance of nonzero winding at any given step is at most $4\exp(-n^2/(8L))$ by the two coordinate bounds for independent centered increments of magnitude at most two. At later steps bound the whole return probability by the average of $|\widehat P|^L$ over the grid. The coefficient tail is $\binom{2L}{L}/4^L\le1/\sqrt L$. Multiply the sum of the two bounds, with the tail factor on the second, by $\sqrt5/2$.

## Close a second wedge as a control

In a triangular disc with $p$ wedges the central area is $p/6$. The other sites have unit area. At the same Dirichlet wall compare $m_p=E_p-pE_6/6$ from the c5 traces. The four-wedge geometry is a synthetic control. The full regular sphere has only five- and six-sided faces.

| Wall | $m_4$ | $m_5$ | Ratio |
|---:|---:|---:|---:|
| 20 | 0.320466 | 0.161382 | 1.98575 |
| 32 | 0.319621 | 0.161017 | 1.98501 |
| 48 | 0.319152 | 0.160815 | 1.98460 |

At wall 20 release the same charged packet at depth six in each geometry. Subtract the six-wedge acceleration as the ordinary background. The ratio of inward responses for four versus five wedges is 2.90868 for the colour and 2.90866 for the weak lower. A common positive factor times $m_p$ cannot give those two readings for either tag. The separate ideal cone angular factors have ratio 2.22853. Comparing an infinite-domain angular factor with a finite-wall energy does not test an exact limiting relation.

**Scope.** The comparison fixes one positive field-energy excess without using the pull. It cancels any energy zero proportional to area. A separate cost per oscillator would change $m_p$ by that cost times $1-p/6$ because the disc has $pL(L-1)/2+1$ modes at wall $L$. The specified quadratic fixes the energy convention here. No measured identity equates it to gravitating mass including stresses. The [recoil and phase controls](../) and the need to compare the reaction of a released mass in common range and clock units remain.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/energy
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.energy.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q "$D"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$D/VacuumEnergy.lean")
~~~
