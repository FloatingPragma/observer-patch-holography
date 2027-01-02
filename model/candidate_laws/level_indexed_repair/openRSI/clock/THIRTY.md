# Thirty scans bound the whole two-level ball within 2.66879839

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Choose two eigenvectors of the predicted relative clock unitary. Ada and Bo keep the [25 pure preparations](POLES.md) and the [five vertical inputs](MIXED_BALL.md) at $z=-1,-5/8,0,5/8,1$. If the absolute discrepancy on all thirty is at most e, then on **every pure or mixed preparation of this pair** it is at most **2.66879839 e**. The simpler factor 2.67 is safe. On the pure sphere it suffices to add just the two poles. No further measurement is needed on either design.

Use the [fixed fringe model](VISIBILITY.md#records-and-test) and simultaneous errors, pooling raw detections before fitting each mixed scan. For $Q_M=|\operatorname{tr}(\rho M)|^2$ the discrepancy is $R=Q_A-Q_U Q_B$. The compression of the predicted U is diagonal. Thus $Q_U$ depends only on z and is quadratic or lower. Use the [reference floor](REFERENCE_FLOOR.md) separately before taking a ratio.

We prove the bound for every polynomial in $V=\mathcal Q+z^2\mathcal Q$, where $\mathcal Q$ denotes real polynomials through total degree two in x,y,z. To place R in this space, $Q_A$ and $Q_B$ are quadratic and the linear term of $Q_U$ needs to vanish. For the two **unitary eigeninputs** it vanishes since the two diagonal entries have equal modulus. The same proof works for diagonal compressions with equal moduli. If the moduli differ, use the separate bound below.

[Exact replay](thirty.py) uses nine lists of interpolation nodes found by numerical search. It checks them by integer arithmetic, then covers one tenth of the sphere with **475 boxes and 594 corners**. A polynomial in V proves that even on pure inputs the factor for this space exceeds **2.66879838**. The witness need not be a realizable discrepancy of contractions.

**General diagonal compression.** If the chosen vectors need not be eigeninputs, the linear term of $Q_U$ can survive. The factor **2.835** works for the larger space $V+z\mathcal Q$. The second test in the replay uses ten sets of nineteen nodes, 286 boxes and 357 corners. On the sphere add $z(x^2-y^2)$ and $2xyz$ to the features below, since $z(x^2+y^2)=z-z^3$ there. The same chord and angular degree bounds apply. A polynomial in this space needs a factor strictly above **2.83475**, so the distinction matters to the interpolation argument.

## Bound every chord at a corner

Use $\theta=\pi i/2$, $\phi=2\pi j/5$ and write

```math
(x,y,z)=(t\sin\theta\cos\phi,\ t\sin\theta\sin\phi,\ \cos\theta).
```

The unit square in i,j with $0\le t\le1$ suffices. Rotation through $2\pi/5$ and the simultaneous reflection $z\mapsto-z,\ \phi\mapsto8\pi/25-\phi$ preserve the nodes and the space. At fixed angles the chord is quadratic, hence

```math
R(t)=\alpha R(1)-\beta R(-1)+(1-t^2)R(0),
\qquad \alpha=(t^2+t)/2,\quad \beta=(t-t^2)/2.
```

At zero use quartic interpolation on the five vertical nodes. Let d bound the sum of absolute cardinal coefficients at that z.

On the sphere use the seventeen features

```math
z^{0:4},\quad xz^{0:3},\quad yz^{0:3},\quad
(x^2-y^2)(1,z^2),\quad 2xy(1,z^2).
```

The exponents in each range include both ends. This spans the restriction of V by $x^2+y^2=1-z^2$. For each endpoint take the best of the candidate reconstructions below. Extend each coefficient vector by zeros to the 27 pure nodes. At the negative endpoint reduce $j+5/2$ modulo one and rotate the coefficients back by the omitted whole steps of $2\pi/5$.

Write u,v for the computed coefficient vectors and a,b for their respective one-norms **plus bounds on the one-norm reconstruction errors**. Keep the cancellation between them by computing

```math
C=\sum_{u_l v_l>0}\min(|u_l|,|v_l|).
```

Since $\alpha\ge\beta\ge0$, at least $2\beta C$ cancels from the triangle bound on $\|\alpha u-\beta v\|_1$. The errors still pay their full triangle bounds. Thus a bound at this corner, in units of e, is the maximum on $[0,1]$ of

```math
\alpha a+\beta(b-2C)+(1-t^2)d.
```

The replay evaluates the endpoint or interior vertex of this quadratic exactly. At $t=1$ only a enters. Thus the same cover also proves the pure claim without using the three mixed readings. For that proof take the maximum only on the sphere and use the angular argument with t fixed at one.

## Extend the corners to the ball

Let M be the global maximum absolute value on the ball. At fixed t the angular degrees are at most four in $\theta$ and two in $\phi$. The absolute second derivatives are bounded by $16M$ and $4M$. To see this, for degree four obtain the second derivative by summing shifts by multiples of $\pi/4$ with weights

```math
(-11/2,\ 2+\sqrt2,\ -1,\ 2-\sqrt2,\ -1/2,\ 2-\sqrt2,\ -1,\ 2+\sqrt2).
```

For degree two use steps of $\pi/2$ with weights $(-3/2,1,-1/2,1)$. Checking each Fourier mode gives its negative squared order. The absolute sums are 16 and 4.

Linear interpolation costs at most the second derivative bound times squared interval length divided by eight. Interpolating in each angle successively on a square of side h in i,j costs at most $0.58\pi^2 h^2 M < 5.8h^2 M$ for positive M. Accept a box only when its largest corner bound is below the chosen upper factor times $1-5.8h^2$. Otherwise quarter it. The depth guard never accepts a box. At a global maximum the accepted inequality proves the claim, including when e vanishes.

## Exact arithmetic and a lower test

Use the [certified coordinates](REFERENCE_FLOOR.md#precision-and-controls) at scale $10^{24}$, including the same trigonometric routine for corners. Coordinate errors are below $10^{-19}$ by the stated bounds on cosine, square roots and products. All features used here have error below $\eta=10^{-16}$ by at most four factors of magnitude at most one and integer rounding after products. For d, evaluate the five cardinal polynomials at the rounded cosine and add $10^{-15}$. The sum of absolute derivatives on the interval is at most $5\cdot4\cdot 2^3/(3/8)^4<10^4$ by the node spacing.

For each basis let N be its matrix of true feature rows and $\bar N$ the rounded one. The code proposes a matrix J at scale $10^{16}$ and checks directly in maximum absolute row-sum norm

```math
\|J\|_\infty<1000,\qquad \|\bar N J-I\|_\infty<10^{-13}.
```

Thus $\|NJ-I\|_\infty<3\cdot10^{-12}=q$, so N is invertible. For a true feature row f write $p=fN^{-1}$ and $u=\bar f J$. Then $\|p-u\|_1\le q\|p\|_1+19\eta\cdot1000$. Consequently using $a=(\|u\|_1+2\cdot10^{-12})/(1-q)$ covers both the computed norm and the error as required. The second endpoint uses the identical bound.

The integer coefficients in the replay's `lower` test multiply $(1,x,y,z,x^2,y^2,z^2,xy,xz,yz)$ followed by $z^2$ times the last nine entries. Compare the value at $t=1, i=844579/10^6, j=937550/10^6$ with the largest value in magnitude on all thirty nodes, allowing $\eta$ times the coefficient one-norm on both sides. For the larger space append $x^2z,xyz$ and use $i=830078/10^6, j=927734/10^6$. Both witnesses test polynomial interpolation only.

Run **python3 -IBS thirty.py** beside `reference_floor.py`.
