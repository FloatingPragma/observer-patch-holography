# Recoil with the reference charges in motion

The four stocks can translate together with a dynamical transverse field. On the specified 12 by 12 periodic chart the lowest lines at three translation phases **exclude one positive mass shell** under either momentum assignment of the [band comparison](BAND.md), even allowing an arbitrary common conversion factor. The calculation bounds the effects of all photon occupations.

**Scope.** The charged lower and three compensating colours move as a rigid neutral object. Its shape, collective hops and coherent preparation are supplied. The result gives no rest-energy reading for the lower alone. The regular chart has neither the defects nor the enrollment gaps of a registered sphere. This is a calculation of an instrument's predictions. No acquisition of these lines is in the Collider archive.

## What the stations compare

In primitive face coordinates $r=(m,n)$ modulo 12, let $a_1=(1,0)$ and $a_2=(0,1)$ denote the equal-pitch translations at $60^\circ$. The two sublattices are A and B. Owners on A prepare the lower at $r$ and the three colours at offsets $a_1,a_2-a_1,-a_2$. Each collective exchange translates all four to B by the same cell shift $s_i\in\{0,a_1,a_2\}$ or executes its inverse. Each constituent keeps its label. On the four disjoint seams the [swap rule](../../../electric.py) writes $(3,-1,-1,-1)$ thirds. Every B destination starts vacant in a forward move.

The receivers compare translation phases $p=(2k,k)$ of the **whole** object and field. A controlled translation and a relative phase reference would give cosine and sine of the phases. The source supplies a coherent plane wave on both sublattices at that phase, with the corresponding longitudinal dressing and radiative vacuum. Station $A_{0,0}$ compares an evolving branch with a parked replica over a coherent choice of durations. Its clock counts continuing comparison records, $\tau=h$ times the count with $h=1/3$. The reference keeps the common static energy. The recorded frequency difference at $k$ minus that at zero defines $K(k)$. An additive energy per occupied stock cancels. An independent signed seam meter at the same station times the matching light mode on separate replicas.

The [replay](cloud.py) gives the following brackets at gain $J=1$, in inverse $\tau$ with one action unit. Work is relative to the zero-phase line. Each rest column applies the [recoil inverse](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L34) at the nominal conversion, separately to each work interval.

| $k$ | $K$ | Rest inference from photon turn | Rest inference from pitch |
|---:|---:|---:|---:|
| $\pi/6$ | 0.127734–0.129351 | 5.95870–6.03572 | 6.29377–6.37502 |
| $\pi/3$ | 0.479245–0.480918 | 5.21819–5.23809 | 6.60035–6.62507 |
| $\pi/2$ | 0.960237–0.962589 | 4.02466–4.03688 | 7.20859–7.22861 |

At $J=1/2$ the same comparison gives work intervals 0.064595–0.064986, 0.241824–0.242191 and 0.484495–0.484859. Both calibrations exclude a common shell at that gain too.

## Motion and the source of the bound

Use the [area-one c2 faces, c4 step and c5 vacuum](../../../SPEC.md#electric-seams). The longitudinal field is the minimum-norm solution of Gauss' law with the four given charges. Each kick $d_i$ changes its divergence by precisely the material charge change. Within each of the three bond orientations the writes sum to zero. The two constant harmonic currents on this torus therefore receive no kick. Subtracting the curl projection from the updated electric readings leaves the longitudinal solution with the same quadratic energy, 0.14100177 at $\kappa=18$. Translation and inversion of the graph give identical same-sublattice Coulomb differences on A and B. The code checks the three moves explicitly.

For oriented boundary $C$, let $U_j$ denote the 143 nonconstant orthonormal face modes of $C^TC$ with eigenvalues $\lambda_j$. The real kick coordinates in a common oscillator phase convention are
$$
 z_{ij}=\frac{d_i^TCU_j}{\sqrt{2\kappa\lambda_j\Omega_j}},
 \qquad \theta_j=2\arcsin(h\sqrt{\lambda_j}/2),\qquad \Omega_j=\sin\theta_j/h .
$$
This is the [single-write normalization](ECHO.md). The joint experiment supplies the continuous free generator $H_f=\sum_j(\theta_j/h)N_j$ between records. It implements the c4 step at integer records. The choice of this lift and simultaneous gain matters. Other lifts can implement the same free step.

Let $T_r$ translate the field by $r$. In the moving frame the basis word for sublattice $a$ and field vector $f$ is
$$
 \frac1{12}\sum_r e^{ip\cdot r}|a,r\rangle T_r f.
$$
Write $R_i=T_{-s_i}$, $D(z)$ for a real Weyl displacement and $L_i=R_iD(z_i)$. A forward exchange takes its field to the translated frame by $L_i$ and contributes $e^{-ip\cdot s_i}$. With the common static term subtracted the block generator is
$$
 H_p=H_f I_2+\frac J2
 \begin{pmatrix}3I&-W^\dagger\\-W&3I\end{pmatrix},
 \qquad W=\sum_i e^{-ip\cdot s_i}L_i .
$$
The exchange part is positive because each $L_i$ is unitary. Each bond adds a nonnegative squared norm of the mismatch between its two amplitudes. The generator acts only on the rigid four-stock family. This controller supplies no mechanism that binds four independent stocks.

### Bounding the full field

Compress onto the vacuum and one-photon subspace $P$ on each sublattice. With $Q=I-P$, put $A=PH_pP$ and $B=PH_pQH_pP$. The complementary block is at least $b=2\min_j\theta_j/h>1.46775$. In computing $B$, only the hopping can leave $P$. The [displacement matrix](release.py) in the compression is
$$
 PD(z)P=e^{-\|z\|^2/2}
 \begin{pmatrix}1&-z^T\\z&I-zz^T\end{pmatrix}.
$$
Multiply the kicks **before** compressing their products. Since translations preserve $P$ and all the shifts are real,
$$
 L_i^\dagger L_j=D(R_i^T R_j z_j-z_i)R_i^T R_j,\qquad
 L_i L_j^\dagger=R_i D(z_i-z_j)R_j^T .
$$
Subtracting the products of the compressed hops gives the two diagonal blocks of $B$ with coefficient $J^2/4$ and the indicated translation phases. No photon cutoff is imposed on the intermediate hop.

For any $s<b$, completing the square in the two subspaces gives
$$
 H_p\ \ge\ [A-B/(b-s)]\oplus s I_Q .
$$
Taking $s=u=\lambda_1(A)$, the variational upper bound, brackets the lowest energy between $l=\lambda_1(A-B/(b-u))$ and $u$. Let $v$ be the lower eigenvalue in the two-dimensional vacuum compression. Its trial vector is the source wave with equal sublattice weights and the relative phase that minimizes the vacuum block. Choose $s=v+(b-v)/10$. The replay checks $\lambda_2(A-B/(b-s))>s$ in each sector. Thus the lowest line is simple and the trial puts weight at least $(s-v)/(s-l)$ on it. At both gains this exceeds 0.73 for all four phases.

The matrix inequalities apply to the unbounded field on its form domain. The finite eigensolves use double precision with a $10^{-9}$ numerical allowance per level. This allowance is separate from the analytic bound on omitted occupations. The numerical evaluation has no interval-arithmetic certificate. [Checks](test_cloud.py) recompute the six kick overlaps in the direct Fourier basis and compare the compressed operator and leakage with a full position calculation on a four by four torus. The latter shares the mode coordinates and displacement primitive.

## A phase counter with all aliases retained

For each of the four preparations use a uniform register of $M=2^{22}$ durations from zero through $M-1$ records. Conditional evolution relative to the parked arm followed by an inverse Fourier read gives a signed frequency bin. Choose the sign so the desired line lies at $hE$ in $(-\pi,\pi]$. Its bracket is more than four bins from the wrap. For a line at bin coordinate $y$, the squared geometric sum at circular distance $d>0$ from $y$ is at most $1/(4d^2)$, using $\sin(\pi d/M)\ge2d/M$ up to $M/2$. The tails beyond four bins have total probability at most $\tfrac12\sum_{n\ge4}n^{-2}\le1/6$.

Assign every other component, including any alias, to a wrong bin. If the weight bound is $w$, a trial is within $\eta=8\pi/(Mh)$ of the desired energy with probability at least $5w/6$. On 1,024 independent preparations the median misses that interval with probability at most $\exp[-2048(5w/6-1/2)^2]$. Summing the four bounds gives less than $3.4\times10^{-11}$ at $J=1$. The parked reference, control over duration and preservation of its coherence are supplied. This is a probability bound for an ideal detector, without draws.

## Can one conversion factor restore the shell?

For photon timing, the seam listener uses the three-record recurrence of the [band test](BAND.md) to obtain $f_i=\theta_i/h$. For pitch, $f_i=2|k_i|c/\Delta$ with $c=\sqrt{3/2}\,\Delta$ per $\tau$. The pitch cancels. Allow an unknown positive common factor $\rho$ so $|cp_i|=\rho f_i$. A common rest energy requires
$$
 \rho^2(D_j-D_i)=K_j-K_i,\qquad D_i=f_i^2/K_i .
$$
Expand each theoretical work bracket by $4\eta$ on each side. This covers one median error and one reported radius for each of the two lines in its difference. Then allow independent relative errors up to 0.1% on every $K_i$ and $f_i$. This is a sensitivity test. No such accuracy has been established on a registered sphere.

At $J=1$ the photon ratios $D_i$ decrease while $K_i$ increase. For pitch, adjacent pairs require $\rho^2$ in 0.31713–0.49511 and 0.26158–0.31088. Those intervals are disjoint. With 0.2% independent errors the pitch intervals overlap and this pairwise test is inconclusive. The same calculation accepts a planted shell with arbitrary common conversion. A momentum-dependent calibration or a different release needs its own comparison.

## Exact pitch shells under a continuous twist

There is a separate obstruction if a controller varies $k$ continuously in the three hopping phases of $H_p$. This extends the finite set of allowed translations to a family of boundary twists. No branch can have energy $d+\sqrt{m^2+c_*^2 k^2}$ on any open interval for constants $m,c_*>0$ and real $d$.

To see this, write $k=(m/c_*)\sinh t$ and $E=d+m\cosh t$. Continue each hopping phase and its inverse by their exponential formulas for complex $t$. Then $H_p-E=H_f+V(t)$, where $V$ is entire and bounded on each compact rectangle. Choose a rectangle containing a real subinterval of the proposed branch and the point $T+i\pi$ with $d-m\cosh T<0$. Project onto all oscillator energies up to a cutoff greater than $\sup\|V\|$ on that rectangle. This space is finite because there are finitely many modes with a positive minimum frequency. On its complement the inverse exists analytically by the Neumann series. The determinant of the resulting finite Schur complement vanishes on the real subinterval, hence throughout the rectangle's interior by the identity theorem. At $T+i\pi$ this gives a negative eigenvalue for a real twist, contrary to positivity. This proof allows any finite gain. It says nothing about a fit at isolated twists, an approximate low-momentum shell or a gapless limit.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.cloud
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_cloud.py
```
