# What a failed return tells a receiver

**1 · Apparatus.** On a [replica](PLAN.md), return one half of a
maximally entangled pair of dimension $d=2$ or $3$. Store the other
half locally. Travel along the old link $U$ and back through the inverse
of the updated link $U'$. Use the same temporal frame identification
at each end, including at the last update before stopping. The
interferometer, reference memory and repeated access without disturbing
the repair are supplied. Receivers 0 and 79 can compare the delivered
counts on each active label. The reference interval per write is
$\pi/(6\log 3)$. The dimensionless drift coefficient $h=1/3$ comes
from the [action calibration](../../unison_loom/ACTION.md).

## 2a · Kinetic energy without choosing a logarithm

Write $U'=U\exp(hE')$. In these frames the return is
$V=U'^\dagger U=\exp(-hE')$. A change of basis at the starting home
conjugates the return if the frame comparisons are transported too.
For $\Phi=d^{-1/2}\sum_i |i,i\rangle$ the return amplitude
$\langle\Phi|(V\otimes I)|\Phi\rangle$ equals $\operatorname{tr}V/d$ in
the chosen block. Thus the probability of failing the projection back
onto $\Phi$ is $p=1-|\operatorname{tr}V|^2/d^2$.

Let $\lambda_i$ be the real eigenvalues of $-iE'$ in this block, and
$x_i=h(\lambda_i-\bar\lambda)$. Their common phase drops out. The
traceless parts of both blocks are orthogonal to the central generator
$Y$. Each contributes $K_d=\sum_i x_i^2/(10h^2)$ to the noncentral
kinetic energy. With $A=|\sum_i e^{ix_i}|=d\sqrt{1-p}$,

$$
d p\ \le\ 2(d-A)\ \le\ 2\sum_i(1-\cos x_i)
\ \le\ 10h^2 K_d .
$$

The first gap is $(d-A)^2/d$. The last inequality holds for every
real lift. Sum $dp/(10h^2)$ over the sampled blocks and seams at a
cut to obtain a lower bound. For any fixed nonconstant centred pattern
scaled towards zero, $dp/\sum_i x_i^2$ tends to one. Thus the linear
coefficient is sharp. Pure block phases give zero. Opposite shifts
by $2\pi$ on two phases preserve the entire return and can make
$K_d$ arbitrarily large if only that return is known.

**A measured guard against wrapping.** Let $S=\max x_i-\min x_i$.
The transfer adds a scalar in each block. The other kick is $-hB$,
with $B$ the sum of two signed skew loop parts weighted by
$6/\mathrm{degree}$, followed by subtraction of a scalar. Each unitary
loop's skew part has operator norm at most one. The weights are at
most $6/5$ each. By the extremal Rayleigh quotients each endpoint of
the spectrum, apart from common shifts, moves by at most
$h^2(12/5)$ in phase. Consequently $|\Delta S|\le J=8/15$.

The two extreme phasors have sum of magnitude $2|\cos(S/2)|$.
Therefore $A\le d-2+2|\cos(S/2)|\le d-2+|S-\pi|$.
At the opening $S=0$. A first crossing of $\pi$ would put one of
two consecutive spreads within $J/2$ of $\pi$. Exclude this through
the requested cut if **every** simultaneous probability upper limit
on that seam and block satisfies

$$
p_{\rm upper}<1-\left(\frac{d-2+J/2}{d}\right)^2 .
$$

With $S\le\pi$, sum $1-\cos(x_i-x_j)\ge 2(x_i-x_j)^2/\pi^2$
over ordered pairs. The left sum is $d^2p$, while the sum of squared
differences is $2d\sum_i x_i^2$. Hence
$K_d\le (\pi^2/4)\,dp/(10h^2)$. A failed guard leaves the lower
bound intact. Comparing two lower bounds alone cannot order the energies.

## 2b · Conditional prediction for six beams

Suppose a receiver independently identifies a region on one physical
cut and calibrates a lower bound $B_0$ on **integrated source energy**
$E$ there from these kinetic readings. This requires a map of the
contacts into the region, common units, and control of double counting
and negative contributions. The detector alone gives none of these.

In a local orthonormal frame compare six twist-free null pencils
$k_i^\pm=u\pm e_i$ with affine normalization $-u\cdot k=1$ at the
cut. The observer measures area expansion $\theta=d\log A_{\rm beam}/d\lambda$
and its rate of change. Let $L_i^\pm$ integrate $-d\theta/d\lambda$
over that same region. Use the same positive volume measure for the
stress components $E,J_i,D_i$ corresponding to $T_{00},T_{0i},T_{ii}$.
If null balance holds there with coupling $\kappa>0$ and omitted
components have nonnegative net null contribution in these directions,
Raychaudhuri's nonnegative expansion-square and shear terms give

$$
L_i^\pm\ge\kappa(E\pm2J_i+D_i),\qquad
\frac16\sum_i(L_i^++L_i^-)\ge\kappa(B_0+P/3),
\quad P=\sum_i D_i .
$$

The mixed components cancel without isotropy. $P\ge0$ gives a floor
$\kappa B_0$. A traceless source gives $4\kappa B_0/3$. The comparison
uses integrals of local beam readings. Predicting a distant ray's
deflection needs its full path. The [null route](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2768)
and [composition premises](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33)
leave the physical stress identification, coupling and geometry open
on these records. Six directions alone do not reconstruct the full tensor.

[Lean](Bound.lean) checks the spectral inequalities, scalar guard,
finite induction and six-direction arithmetic. The instrument model,
spectral representation, step bound and optical hypotheses are inputs.

~~~sh
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/fringe/Bound.lean)
~~~
