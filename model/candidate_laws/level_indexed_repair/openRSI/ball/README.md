# How much does a mass raise the entropy of a wave packet in a ball?

**2 January 2027 · Theorems, standard mathematics.** The note belongs to the Physics Commons problem [Does a larger mass always raise the entropy of a wave packet in a ball?](https://github.com/OpenRSI-Foundation/physics-commons/issues/20426) Both questions of that problem stay open.

A wave packet sits inside a ball in empty space. Observers who can measure only inside the ball try to tell it from the vacuum. The relative entropy $S$ of the two states measures how well this can be done. Here a packet is a coherent state of a free scalar field. At time zero its field and its rate of change are smooth and vanish outside a smaller region inside the ball. For a field without mass there is an exact formula for $S$. For a field with a mass no closed formula is known. This note proves a lower and an upper bound for every mass. The lower bound is the massless formula with the mass term added to the energy density. So in two or more space dimensions a mass never makes the entropy smaller than it is for the massless field with the same field and the same rate of change at time zero.

**Example.** A packet has the energy $E=1$ eV. At time zero it lies in a ball of radius $\rho=0.5$ micrometres. The observers measure in the concentric ball of radius $R=1$ micrometre. Then $RE/(\hbar c)=5.07$ and

```math
11.9\ \le\ S\ \le\ 31.9
```

for every mass $m > 0$ of the field. The two numbers are $\frac34\pi$ times and $2\pi$ times $RE/(\hbar c)$, rounded outwards. This holds for a coherent state of a free scalar field in the vacuum of flat spacetime. The complete proofs are in [PROOFS.md](PROOFS.md).

**For the Gravity team** (the team that studies gravity in level-indexed repair). The lower bound for an excitation of energy $E$ and radius at most $\rho$ in a ball of radius $R > \rho$ is

```math
S\ \ge\ \pi\,\frac{R^2-\rho^2}{R}\,E ,
```

in units with $\hbar=c=1$. In other units divide the right-hand side by $\hbar c$. This is part of Corollary 4. It needs all of the following conditions.

* The field is a free real scalar field of mass $m > 0$ in flat spacetime.
* The excitation is a coherent state. Its initial data $f$ and $g$ at time zero, in the rest frame of the ball, are smooth and vanish for $|x| > \rho$.
* $E$ is the energy of these data, $E=\frac12\int(g^2+|\nabla f|^2+m^2f^2)\mathrm{d}x$. This is the expected energy above the vacuum.
* $S$ is the relative entropy between this state and the vacuum of the same mass, for all observables of the double cone over the ball.

The corollary says nothing about other states, interacting fields or curved space.

## What the observers record and compare

**Units and region.** We use $\hbar=c=1$. Let $d\ge1$ be the dimension of space, $R > 0$ and $B$ the open ball of radius $R$ around the origin of $\mathbb R^d$. The *double cone* over $B$ is the set of spacetime points $(t,x)$ with $|t|+|x| < R$. Every path of a signal through one of these points crosses $B$ at time zero.

**The packet.** Let $m > 0$. A coherent state of the free scalar field of mass $m$ is the vacuum displaced by a classical wave. It is described at time zero by the expected field $f$ and the expected time derivative $g$ of the field. We call $(f,g)$ the *initial data*. They are real functions. $C_c^\infty(B)$ is the space of smooth functions on $\mathbb R^d$ that vanish outside a compact subset of $B$. The *energy* is

```math
E=\frac12\int_B\big(g^2+|\nabla f|^2+m^2f^2\big)\,\mathrm dx .
```

**The comparison.** $S_m(f,g)$ is Araki's relative entropy between the coherent state with initial data $(f,g)$ and the vacuum of mass $m$, for the algebra of all observables of the double cone over $B$. It has two readings.

* *Repeated trials.* Let a measurement in the double cone have outcomes $i$ with probabilities $p_{i}$ for the packet and $q_{i}$ for the vacuum. Then $\sum_{i}p_{i}\ln(p_{i}/q_{i})\le S_m(f,g)$, because relative entropy does not increase when one restricts the observables or measures them ([Uhlmann 1977](https://doi.org/10.1007/BF01609834)).
* *The modular flow.* The vacuum defines the flow $\sigma_{s}(A)=\Delta^{\mathrm is}A\Delta^{-\mathrm is}$ on the observables $A$ of the double cone, where $\Delta$ is the modular operator and $s$ is real. For a coherent state $S_m(f,g)$ is the expected value of the modular Hamiltonian $-\ln\Delta$, which is zero in the vacuum ([Longo 2019](https://doi.org/10.1007/s11005-019-01196-6), [Ciolli, Longo and Ruzzi 2020](https://doi.org/10.1007/s00220-019-03593-3)). This operator itself is no observable of the double cone. The value is the same if the two states are exchanged. The inverse displacement turns the packet into the vacuum and the vacuum into the packet with the data $(-f,-g)$, and $S_m$ is even in the data.

**The lower weight.** Put

```math
\beta(x)=\frac{R^2-|x|^2}{2R},\qquad
Q_m(f,g)=\pi\int_B\Big[\beta\,\big(g^2+|\nabla f|^2+m^2f^2\big)+\frac{d-1}{2R}\,f^2\Big]\mathrm dx .
```

For $d\ge2$ the massless field is defined on the same initial data, and its entropy is known: $S_0=Q_0$. For $d=1$ the one-particle space of the massless field contains only data with $\int g \mathrm{d}x=0$. There $Q_m$ is used as an explicit expression without reference to a massless field.

**The upper weight.** Let $\sigma$ be the rotation invariant probability measure on the unit sphere of $\mathbb R^d$. For $d=1$ the points $1$ and $-1$ have the weight $\frac12$ each. Put

```math
M_k(x)=\int\frac{\mathrm d\sigma(e)}{(R-x\cdot e)^k},\qquad w=\frac1{M_1},\qquad c=w^2M_3-\frac{|\nabla w|^2}{w} .
```

The number $R-x\cdot e$ is the distance of $x$ from the tangent plane of the ball at the point $Re$. So $w$ is the harmonic mean of the distances to all tangent planes. The functions $w$ and $c$ do not depend on the mass, and $c\ge0$. With $r=|x|$ they are

```math
\begin{aligned} d=1:&\quad w=\frac{R^2-r^2}{R}=2\beta,& c&=\frac1R,\\ d=2:&\quad w=\sqrt{R^2-r^2},& c&=\frac{2R^2-r^2}{2(R^2-r^2)^{3/2}},\\ d=3:&\quad w=2r\Big(\ln\frac{R+r}{R-r}\Big)^{-1},& c&=\frac{R\,w^2}{(R^2-r^2)^2}-\frac{w'^2}{w}. \end{aligned}
```

In every dimension $R-|x|\le w\le R$, $w(0)=R$ and $c(0)=1/R$. For $d\le3$ the weight $w$ vanishes at the boundary of the ball.

## Theorems

**Theorem 1 (lower bound).** For all $d\ge1$, $m > 0$ and $f,g\in C_c^\infty(B)$,

```math
S_m(f,g)\ \ge\ Q_m(f,g).
```

For $d\ge2$ this reads

```math
S_m(f,g)\ \ge\ S_0(f,g)+\pi m^2\int_B\beta f^2\,\mathrm dx .
```

**Theorem 2 (upper bound).** For all $d\ge1$, $m > 0$ and $f,g\in C_c^\infty(B)$,

```math
S_m(f,g)\ \le\ \pi\int_B\Big[w\,\big(g^2+|\nabla f|^2+m^2f^2\big)+c\,f^2\Big]\mathrm dx .
```

**Corollary 3.** Let $f,g\in C_c^\infty(B)$ and $m > 0$. Let $d=1$, or let $d=3$ and let $f$ and $g$ be radially symmetric. Then

```math
Q_m(f,g)\ \le\ S_m(f,g)\ \le\ 2\,Q_m(f,g)+\frac\pi R\int_Bf^2\,\mathrm dx .
```

In particular, for these data and $f=0$ the entropy is $Q_m$ times a factor between one and two, for every mass.

**Corollary 4.** Let $d\ge1$, $m > 0$, and let $f,g\in C_c^\infty(B)$ vanish outside the ball $|x|\le\rho$ with $\rho < R$. Then

```math
\pi\,\frac{R^2-\rho^2}{R}\,E\ \le\ S_m(f,g)\ \le\ 2\pi R\,E .
```

The upper bound is known, see [below](#what-was-known-before). For $\rho=R/2$ the two sides differ by the factor $8/3$.

The next theorem extends the lower bound to all vectors of the local one-particle space. Let $\omega=(m^2-\nabla^2)^{1/2}$ on $\mathbb R^d$. Let $V_{+}$ be the closure of $C_c^\infty(B)$ in the norm $\langle f,\omega f\rangle^{1/2}$ and $V_{-}$ its closure in the norm $\langle g,\omega^{-1}g\rangle^{1/2}$. For $f\in V_{+}$ and $g\in V_{-}$ the entropy $S_m(f,g)$ is defined in the same way, with values in $[0,\infty]$.

**Theorem 5.** Let $d\ge1$, $m > 0$, $f\in V_{+}$, $g\in V_{-}$ and $S_m(f,g) < \infty$. Then $f$ is in the closure of $C_c^\infty(B)$ in the norm $(\int_B(\beta|\nabla f|^2+\beta^{-1}f^2)\mathrm{d}x)^{1/2}$, the restriction of $g$ to $B$ is a function with $\int_B\beta g^2\mathrm{d}x < \infty$, and $S_m(f,g)\ge Q_m(f,g)$.

**Corollary 6.** For all $d\ge1$ and $m > 0$ there is a bounded operator $M_m$ on $L^2(B)$ with $S_m(0,g)=\pi\langle g,M_mg\rangle$ for all $g\in L^2(B)$, and

```math
\beta\ \le\ M_m\ \le\ w ,
```

where $\beta$ and $w$ act by multiplication.

## Worked example

Let $d=3$, $R=1$, $f=0$ and $g=(1-r^2)^3$. This $g$ is a limit of functions in $C_c^\infty(B)$, and both bounds of Corollary 3 hold for it as well. The massless entropy is

```math
S_0=\pi\int_B\beta g^2\,\mathrm dx=4\pi^2\int_0^1\frac{1-r^2}2\,(1-r^2)^6\,r^2\,\mathrm dr=4\pi^2\cdot\frac{1024}{109395}=0.3695 .
```

With a mass the entropy lies between $0.3695$ and $0.7391$, whatever the mass is. The table shows numerical values from a lattice. They come from [check.py](check.py) and are no part of the proofs. The last two columns belong to the data $g=0$ and $f=(1-r^2)^3$.

| $mR$ | $S_m/Q_m$ for $(0,g)$ | upper bound of Corollary 3 | $S_m/Q_m$ for $(f,0)$ | upper bound of Corollary 3 |
|---|---|---|---|---|
| 0 | 1.000 | 2 | 1.000 | 2.182 |
| 1 | 1.142 | 2 | 1.150 | 2.169 |
| 2 | 1.260 | 2 | 1.288 | 2.140 |
| 4 | 1.382 | 2 | 1.424 | 2.083 |
| 8 | 1.449 | 2 | 1.475 | 2.031 |

The row $mR=0$ tests the lattice. There the exact value is one.

## What one observer can predict for another

Alice prepares the packet. She knows its energy $E$ and a radius $\rho$ outside of which the data vanish at time zero. Bob measures only in the double cone over the ball of radius $R > \rho$. Under the conditions listed for the Gravity team above Alice can tell him two things without knowing the mass of the field.

* The entropy $S$ of his comparison with the vacuum is at least $\pi E(R^2-\rho^2)/R$.
* For every detector of his with outcome probabilities $p_{i}$ for the packet and $q_{i}$ for the vacuum, $\sum_{i}p_{i}\ln(p_{i}/q_{i})\le2\pi RE$.

The first statement concerns the entropy for all observables of the double cone. A single detector can give less, and even the best measurement on one packet at a time need not reach $S$.

## How the proofs work

**Theorem 1 and Theorem 5.** The entropy is a function of two quadratic forms on functions $f$ on the ball ([proof](PROOFS.md#the-entropy-in-the-one-particle-space)). One form is $\langle f,\omega f\rangle$. The other is the smallest value of $\langle u,\omega u\rangle$ among all extensions $u$ of $f$ to $\mathbb R^d$.

Both forms are smallest values of the integral of $|\nabla U|^2+m^2U^2$ over the Euclidean space $\mathbb R^{d+1}$ that is cut along the ball. The cut space can be mapped conformally to $(0,2\pi)\times\mathbb H^d$ without one point, where $\mathbb H^d$ is the hyperbolic space. The angle $\theta\in(0,2\pi)$ runs from one side of the ball to the other. The mass term becomes a potential that is symmetric under $\theta\to2\pi-\theta$ and does not decrease on $[0,\pi]$. At $\theta=0$ it equals the mass term of $Q_m$ ([proof](PROOFS.md#the-euclidean-variational-problem)).

With finitely many degrees of freedom the reduced density matrix would be an ordered product of exponentials of oscillator Hamiltonians $K_{\theta}$. For a product with this symmetry and this monotonicity an operator inequality on chaotic order gives $-\ln\rho\ge2\pi K_0$ ([proof](PROOFS.md#ordered-products-and-finitely-many-modes)). The condition $K_{\theta}\ge K_0$ alone is too weak, and [Remark 15](PROOFS.md#ordered-products-and-finitely-many-modes) has a counterexample with one oscillator.

The field has no density matrix, and the entropy is an unbounded function of the two forms. The proof rewrites the claim as two inequalities with bounded continuous functions. These pass to the limit of infinitely many modes ([proof](PROOFS.md#the-limit-to-the-field)).

**Theorem 2.** Every half-space that contains the ball gives an upper bound with the weight $R-x\cdot e$. For $f=0$ the harmonic mean of these weights is an upper bound as well. For $f\ne0$ the initial data are written as an average of the data $(\lambda_{e}f,\lambda_{e}g)$ with $\lambda_{e}=w/(R-x\cdot e)$. Then the convexity of the entropy is used ([proof](PROOFS.md#the-upper-bound)).

**Corollaries 3, 4 and 6** follow from the theorems ([proof](PROOFS.md#consequences)). For radial data in three dimensions the function $rf(r)$ reduces the problem to odd functions in one dimension.

## What was known before

**The massless field.** [Hislop and Longo (1982)](https://doi.org/10.1007/BF01208372) found the modular flow of the double cone for the massless field. [Longo and Morsella (2023)](https://doi.org/10.1007/s00220-022-04617-1) give the modular Hamiltonian on initial data, which contains the formula $S_0=Q_0$ for $d\ge2$, see also [Hollands, Longo and Morsella (2026)](https://arxiv.org/abs/2602.03606).

**Upper bounds.** [Longo (2025)](https://doi.org/10.1007/s00220-025-05261-1) proved $-\ln\Delta\le2\pi RP$ with the Hamiltonian $P$ in a general setting. [Hollands, Longo and Morsella (2026)](https://arxiv.org/abs/2602.03606) obtained $S_m\le2\pi RE$ for the free field from the bounds by half-spaces. [Bostelmann, Cadamuro and Minz (2023)](https://doi.org/10.1007/s00023-023-01311-3) state the inequality for an interval and the two half-lines that contain it, with reference to [Borchers (2000)](https://doi.org/10.1063/1.533323). The modular Hamiltonian of a half-space is due to [Bisognano and Wichmann (1975)](https://doi.org/10.1063/1.522605). For $f=0$ Theorem 2 is a direct consequence of these bounds. For data that are concentrated near one point away from the centre the bound by the nearest half-space is stronger than Theorem 2.

**Lower bounds.** For excitations that are sharply localized and have high energy, [Arias, Blanco, Casini and Huerta (2017)](https://doi.org/10.1103/PhysRevD.95.065005) argue for bounds in general theories. They use thin double cones along a null segment inside the region and assume that the excitation moves nearly in a null direction and that the theory is conformal at short distances. For the double cone over a ball this gives $2\pi\beta(x)$ times the energy in this limit (from equation (10) of the [arXiv version](https://arxiv.org/abs/1611.08517); equation (17) as printed there has the factor $\pi$ in place of $2\pi$). We did not find a lower bound for general data at $m > 0$ in the literature.

**Numerical results and formulas for the interval.** [Bostelmann, Cadamuro and Minz (2023)](https://doi.org/10.1007/s00023-023-01311-3) computed the operator $M_m$ numerically, up to normalization, for $d=1$ and $d=3$. For $d=1$ their values lie between $\beta$ and the smaller of the weights of the two half-lines. [Minz and Tonni (2026)](https://doi.org/10.1007/JHEP08(2026)127) study an interval on the half-line. [Arias and Fondevila (2026)](https://arxiv.org/abs/2611.21739) give a formula for the interval and every mass in terms of a linear integral equation. [Baranov (2024)](https://arxiv.org/abs/2412.13777) argues that for large mass the weight on the interval becomes $R-|x|$.

**Tools.** The inequality on chaotic order is due to [Ando (1987)](https://doi.org/10.1007/BF01456197) and [Fujii, Furuta and Kamei (1993)](https://doi.org/10.1016/0024-3795(93)90327-K). [Casini, Huerta and Myers (2011)](https://doi.org/10.1007/JHEP05(2011)036) used the conformal map for the entanglement entropy of a ball.

**A different comparison.** For a half-space recent papers find entropies that decrease for large mass ([arXiv:2502.09796](https://arxiv.org/abs/2502.09796), [arXiv:2511.20244](https://arxiv.org/abs/2511.20244), [arXiv:2609.12676](https://arxiv.org/abs/2609.12676)). There the coherent state is defined by a fixed test function on spacetime, and the initial data change with the mass. Here the initial data are fixed.

## What it says about level-indexed repair

No measurement on the law enters this note. The free field, its vacuum, the flat ball and the packets are supplied. The note makes no claim that the law has such a field.

**The reading that would be needed.** Named observers would have to keep the following records.

* *A preparation.* One observer repeats an opening with and without a packet and records which case it was. The field and its rate of change at the start of the packet are known in the units of these observers and vanish outside a region of radius $\rho$.
* *A detector inside the ball.* Observers whose records belong to the double cone register the outcomes in both cases. In the limit of many trials their frequencies give the sum $\sum_{i}p_{i}\ln(p_{i}/q_{i})$, which is at most $S$.
* *The modular flow.* The undisturbed state $\varphi$ would have to define a modular flow $\sigma_{s}$ on the observables behind the records of the observers in the ball. If the packet is made by a Weyl operator $W$ of the ball, then $S=\mathrm i\frac{\mathrm d}{\mathrm ds}\varphi(W^{\ast}\sigma_{s}(W))$ at $s=0$ ([proof](PROOFS.md#the-entropy-in-the-one-particle-space)). This value can be compared with both bounds. The generator of the flow is no observable of the ball.

Before the theorems apply, the trials must be independent repetitions of the same preparation. The records must be shown to have an effective description as a free real scalar field of mass $m > 0$ in its vacuum on flat spacetime. The packet must be a coherent state of this field with smooth initial data that vanish outside the smaller ball. The energy of the packet and the two radii must be calibrated in common units. All of this is open.

## What is open

1. **Question (a) of the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/20426).** Is $S_m(f,g)$ nondecreasing in $m$ on $(0,\infty)$ for fixed initial data? For $d\ge2$ Theorem 1 compares a positive mass with mass zero. It does not compare two positive masses. The method does not give this either. For a system of two oscillators with the same structure a larger potential can lower the momentum part, and [check.py](check.py) computes an example.
2. **Question (b) of the problem.** Is there a constant $C$ with $S_m\le[1+C(mR)^2\ln(e/(mR))]S_0$ for $mR\le1$, $d=3$ and all initial data? The upper bound of Theorem 2 does not tend to $S_0$ for small mass, so it gives no answer.
3. Is the factor two in Corollary 3 optimal for $f=0$ and $d=1$? In the limit of large mass we expect this, because $R-|x|=2\beta(x)$ at $x=0$.
4. Regions other than balls and half-spaces. For them a conformal map to a product space is missing.

## Check

Run `python3 -IBS check.py`. The [program](check.py) checks the conformal identities, the constant $(d-1)/(2R)$ and the weights $w$ in exact arithmetic and the weight $c$ by quadrature, tests the inequality for ordered products on random examples and computes the table above. Three controls must fail: a larger constant in place of $(d-1)/(2R)$, an ordered product without monotonicity, and the factor $1.4$ in place of $2$ in Corollary 3.

The proofs were checked by independent readings with AI tools. Review by people is still to come.
