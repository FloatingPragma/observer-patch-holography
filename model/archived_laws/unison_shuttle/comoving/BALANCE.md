# What pays for a rise between two cuts?

**2a · The reading.** Homes 0 and 79 can compare the
[delivered records](../fringe/PLAN.md) on the [selected intervals](PLAN.md).
Each active write uses its origin's reference clock. Grouping equal
labels into simultaneous spatial cuts is a hypothesis. So is identifying
$X=\alpha(K_{\rm field}+V)$ with part of the proper energy at each cut,
with one fixed positive conversion $\alpha$. Report the bound in action
units by taking $\alpha=1$. A mean bound transfers to a physical mean
only with a common conversion or a recomputation with the individual
conversions.

## 2b · The proposed comoving account

Use signature $(-+++)$ and light speed one. Let $n$ be the future unit
normal, $\gamma$ the spatial metric, $N>0$ the lapse and $D_i$ the
spatial derivative. Follow these normals with zero shift, including the
domain boundary. This need not follow a moving fluid. Define
$\Theta_{ij}=\tfrac12\mathcal L_n\gamma_{ij}=-K_{ij}$ and
$\theta=\mathrm{tr}\,\Theta$. For total matter and field stress $T$
the normals measure $\rho=T(n,n)$, $j_i=-T(n,e_i)$ and
$S_{ij}=T(e_i,e_j)$ in a spatial frame. Set $q=-n_b\nabla_a T^{ab}$
for any input from outside the counted sectors. Internal exchanges
cancel in $q$, which vanishes under local conservation.

The normal projection gives
$n(\rho)+\theta\rho+D_i j^i+2j^i D_i\log N=q-S^{ij}\Theta_{ij}$
([Gourgoulhon, §5.2.2, eq. 5.12](https://arxiv.org/pdf/gr-qc/0703035#page=73)).
Since $\partial_t dV=N\theta\,dV$, integrate by parts in space.
With $s$ the outward unit normal within each cut, $E=\int\rho\,dV$
and integrals spanning the interval,

$$
\Delta E=Q-W-F-L,\qquad
Q=\int Nq\,dVdt,\quad W=\int N S^{ij}\Theta_{ij}\,dVdt,
$$

$$
F=\int dt\oint N j^i s_i\,dA,\qquad
L=\int j^i D_i N\,dVdt.
$$

Synchronous time ($N=1$) gives $L=0$. A closed slice has $F=0$.
A finite domain requires an actual bound on boundary flow.
For $Q\le0$, $F\ge0$ and $W\ge0$, **$\Delta E\le0$** in this frame.
Isotropic pressure gives $S^{ij}\Theta_{ij}=p\theta$. With anisotropic
stress even increasing proper volume need not give positive work.
A growing survey can also have a moving boundary.

Keep fixed counts $n_\pm$ and rest energies $m_\pm$ on each interval.
Write $E=X+n_+m_++n_-m_-+H$, including any additional kinetic or
stored energy in $H$. Then

$$
\Delta X=-\Delta H+Q-W-F-L.
$$

On the joint confidence event a positive lower limit $D$ on the mean
rise requires at least $D$ of mean funding on the right. In the closed
synchronous account above this forces a mean loss of at least $D$ from
$H$. A field plus constant rest energies alone would fail. Negative
work, inflow, a different clock assignment or a different energy
identification remain alternatives. The implication uses the same
weights throughout and gives no individual lower bound from a mean.

## A separate conditional curvature test

If Einstein's constraint holds, write $K=\mathrm{tr}\,K_{ij}$,
$A_{ij}=K_{ij}-K\gamma_{ij}/3$. Restoring $G$ and placing $\Lambda$
on the geometric side of Einstein's equation gives
$R+\tfrac23K^2-|A|^2=16\pi G\rho+2\Lambda$
([Gourgoulhon, eq. 1](https://arxiv.org/pdf/0704.0149#page=2)).
Use each cut's own proper volume measure. Set
$\mathcal R=\int R\,dV$, $B=\int K^2\,dV$, $C=\int |A|^2\,dV$
and $\mathcal V=\int dV$. Subtract the two constraints to obtain

$$
\Delta\mathcal R=16\pi G\,\Delta E+
2\Lambda\Delta\mathcal V-\tfrac23\Delta B+\Delta C.
$$

For two histories with equal changes in $\mathcal V,B,C$ and energy
outside $X$, the difference in $\Delta\mathcal R$ equals $16\pi G$
times the difference in $\Delta X$. A compensating loss in $H$ can
erase the total energy difference. The records alone fix neither these
matching conditions nor a curvature or clock response.

[Balance.lean](Balance.lean) verifies the finite algebra, including
pooling and the trace split. The projection, geometric constraints and
identification of readings with their terms are external hypotheses.
