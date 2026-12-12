# The angular speed check

**A repeated join makes long waves faster along the joined direction.** The transverse speed stays fixed. Turning the join through 60° changes the measured shear and leaves the inferred optical area unchanged. As the joins become sparse, each costs one regular-face equivalent. This agrees with the [isolated return limit](LIMIT.md) by a second calculation.

[Design](DESIGN.md#independent-angular-check) · [Signed arrivals](angular.json) · [Replay](angular.py) · [Finite energy and area algebra in Lean](Angular.lean)

## What the ports report

Use unit face pitch and basis $b_1=(1,0)$, $b_2=(1/2,\sqrt3/2)$. A period spans $Lb_1,Lb_2$ and originally carries $N=L^2$ faces. Compare the unaltered chart with joining the origin to its neighbour in direction $u=b_1$ or $b_2$ in each period. The joined faces share one magnetic value. Their c2 weights add to two, so the total weight remains $N$. All other seams retain their multiplicities.

The simulation labels a port by its period and local face index. Launch one unit electric circulation at each port of the central period on fresh copies. Start with zero magnetic signal. Each port in the centre and eight neighbours reports its signed magnetic reading after one c2 comparison. The [record](angular.json) stores nonzero readings as receiver, launcher and signed sixths. The periodic chart, copies and common comparison rule are supplied. These are simulated means on regular patches using the Collider step, with its code hashes in the record.

A $3\times3$ array suffices because one step reaches at most adjacent periods. Its index order on either axis is $0,+1,-1$. Let $B_m$ be the matrix of readings in period $m$. With $h=1/3$, the magnetic update gives $B=-hM^{-1}C^\top C$ for all launches, where $M$ contains the face weights and $C$ is the seam-by-face incidence. A missing boundary term would change an adjacent report.

For a unit wave normal $p$ and phase setting $\alpha$, the replay forms

$$
 T=\sum_{m} e^{i\alpha p\cdot(m_1b_1+m_2b_2)}(-h B_m).
$$

This reconstructs the Bloch matrix at wave number $k=\alpha p/L$ up to reversal of $k$ by the choice of transfer orientation. The recorded one-step rule is continued periodically. Arbitrary $\alpha$ need not be an allowed mode of the nine-period recording apparatus.

Reciprocity gives $M_i T_{ij}=M_j\overline{T_{ji}}$. Multiplying each nonzero entry by $\sqrt{|T_{ji}|/|T_{ij}|}$ therefore implements the similarity $M^{1/2}TM^{-1/2}$ using measured opposite gains. The result is Hermitian. Its lowest eigenvalue $\mu$ obeys $2(1-\cos\theta)=\mu$ for the positive c2 phase advance $\theta$. Thus the squared phase speed along this normal is

$$
 v_\alpha^2(p)=\left[\frac{2L}{\alpha}\arcsin(\sqrt\mu/2)\right]^2 .
$$

## Derive the long-wave response

Fix $L$ first. On a cell of the original triangular chart impose $f(x+Lb_i)=e^{itL p\cdot b_i}f(x)$, with $k=tp$. For the joined chart also require $f(0)=f(u)$. Counting the equal values twice in the old norm implements the new weight exactly. The locked bond contributes zero to the old sum of squared differences. The Rayleigh quotient for $\mu$ is consequently $h^2$ times that sum, each bond counted once, divided by the old squared norm.

At zero phase the lowest eigenvector is constant and simple by connectivity. The finite Hermitian problem has analytic entries and a fixed joined subspace. The simple root and a normalized eigenvector are analytic near zero, for example by fixing the mean of the eigenvector to one and solving on the complement of the constants. Conjugation reverses $t$, so the eigenvalue is even. The normalized eigenvector has the form $1+itw(x)+O(t^2)$ with real $w$. The boundary phases imply $w(x)=p\cdot x+\phi(x)$ for periodic $\phi$. The join requires $\phi(u)-\phi(0)=-p\cdot u$.

Write $v$ for the three forward bond directions $b_1,b_2,b_1-b_2$. Expanding the minimizing eigenvector gives a lower bound on the quadratic coefficient by the minimum below. Conversely, $e^{itw(x)}$ is a valid trial function for every admissible $\phi$, giving the matching upper bound. Thus

$$
 \mu(tp)=\frac{h^2t^2}{N}
 \min_\phi\sum_{x,v}\big[p\cdot v+\phi(x+v)-\phi(x)\big]^2+O_L(t^4).
$$

The mixed term vanishes by summing the periodic differences in each direction. The affine cost is $3N|p|^2/2$. It remains to minimize the squared gradient under one drop constraint.

On the **open** periodic graph let $P$ be the orthogonal projection of the $3N$ bond coordinates onto periodic gradients. For the selected unit bond coordinate $e$, write $z=Pe$ and $R=\|z\|^2$. Then $\langle z,\nabla\phi\rangle=\phi(u)-\phi(0)$. Completing the square gives the minimum $(p\cdot u)^2/R$, attained by the gradient $-(p\cdot u)z/R$. The projection has rank $N-1$ because only constants have zero gradient. Translations and rotations by 60° permute the bonds up to orientation and preserve the period lattice. All diagonal entries coincide. Taking the trace gives Foster's sum $3NR=N-1$.

Since $\theta^2=\mu+O(\mu^2)$, the limiting squared phase speed is $p^\top Dp$ with

$$
 D_0=\tfrac16 I,\qquad
 D=h^2\left(\tfrac32 I+\frac{3uu^\top}{N-1}\right).
$$

## The area and the finite readings

For a fixed period the low-frequency modes occupy the ellipse $k^\top Dk\le\theta^2$ to leading order. The zero at $k=0$ is unique modulo reciprocal periods because zero energy requires a constant across all bonds. The other bands stay separated near zero. The ellipse area is $\pi\theta^2/\sqrt{\det D}$. Both charts use the same period translations and clock, so their long-wave mode density ratio is

$$
 r_N=\sqrt{\det D_0/\det D}=\sqrt{(N-1)/(N+1)},\qquad
 1-1/N\le N(1-r_N)\le 1 .
$$

The bounds follow by squaring $(N-1)/N\le r_N\le N/(N+1)$. The calibrated loss $N(1-r_N)$ tends to one. Here the wavelength first grows far beyond a fixed period, then $L$ increases. The [single-join calculation](LIMIT.md#finite-records-and-the-order-of-limits) grows the regular neighbourhood before narrowing its spectral filter. Agreement of the limits does not make the two finite measurements interchangeable.

The replay uses $(4v_{0.04}^2-v_{0.08}^2)/3$ in each direction to cancel the leading quadratic dispersion at fixed $L$. The 0° and 90° readings give the two diagonal entries. Subtracting their mean from the 45° reading gives $D_{xy}$. Subtract that shear from the same mean to predict the held −45° reading.

| Side $L$ | Horizontal join $D_{xx}$ | Rotated join $D_{xy}$ | Loss for either join | Unchanged |
|---:|---:|---:|---:|---:|
| 4 | 0.1888889 | 0.0096225 | 0.97062 | 0 |
| 8 | 0.1719577 | 0.0022911 | 0.99231 | 0 |
| 12 | 0.1689977 | 0.0010094 | 0.99655 | 0 |
| 16 | 0.1679739 | 0.0005660 | 0.99805 | 0 |

The horizontal transverse entry is 0.1666667 throughout. Losses use the unrounded matrices. The replay checks tensor entries within $4\times10^{-9}$ of the prediction, the held reading within $5\times10^{-9}$ and the loss within $10^{-4}$. These checks concern the tested angles and sizes. The expansion has no asserted uniform finite-angle error in $L$.

For an independent numerical check, assemble one cell with a complex phase on each edge crossing a period boundary, use the opposite diagonal orientation $b_2-b_1$ and identify the joined columns. If $A$ is that incidence, solve $A^*Af=\lambda Mf$ directly. The 96 signed transfer matrices agreed with $-M^{-1}A^*A/3$ to within $3\times10^{-16}$ after matching the phase orientation. The independently extrapolated tensors, held readings and losses agreed with their analytic predictions within $10^{-10}$, $2\times10^{-10}$ and $1.2\times10^{-7}$ respectively. These are floating-point comparisons.

[Angular.lean](Angular.lean) checks the gradient bound and its attaining vector, the zero-cross-term reduction, the three-direction identity, the conversion from the Foster sum, the resulting stiffness, determinant ratio and finite bounds. The periodic graph representation, symmetry and trace argument, Bloch expansion and optical interpretation are the analytic steps above. The measurement calibrates a two-dimensional optical area. A shared proper ruler, fixed three-volume, material clock and relation to the entropy of a particular source remain separate premises.

From RER with the sibling Collider checkout and Lean dependencies available run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area
python -B -m "$m.angular" --verify
f="$PWD/$d/Angular.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
