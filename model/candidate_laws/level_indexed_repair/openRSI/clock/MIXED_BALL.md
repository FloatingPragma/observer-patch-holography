# Five more clock scans cover every mixed input of a pair

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Ada and Bo use the [same 25 settings](VISIBILITY.md#records-and-test) with the internal clock unread, then take five more pairs of scans. They can bound the discrepancy on any mixture of pure preparations in the plane by **3.323 times** the largest discrepancy in the thirty comparisons. This uses the same factor as the [pure test](POLES.md). We make no claim of optimality for the larger design. The extension to [many levels](TWO_ANCHORS.md) uses absolute scans.

**Improved bound on these same scans.** The [joint interpolation proof](THIRTY.md) gives 2.66879839 on an eigenpair or any diagonal compression with equal moduli. It gives 2.835 for general diagonal compression. The separate chord estimate below remains valid.

## What to add

Keep the two fixed contractions A and B and the diagonal compression of the predicted U. Use $Q_M=|\operatorname{tr}(\rho M)|^2$, $W=Q_U$ and $R=Q_A-WQ_B$ as before. The extra settings use the two eigeninputs with classical probabilities $(1+z)/2,(1-z)/2$ at

```math
z=-1,-5/8,0,5/8,1.
```

These include the two pure poles. Pool raw detections at each spatial phase before fitting the contrast. Averaging squared contrasts of separately fitted subensembles would measure a different quantity. Require stationary response, no input-dependent filtering and simultaneous error bounds including preparation, phase and fit uncertainties.

**Proof.** Let e bound the absolute discrepancy on all thirty settings. On the vertical diameter $D(z)=R(0,0,z)$ is a quartic or lower. Its five interpolation polynomials $\ell_i$ satisfy $\sum_i|\ell_i(z)|\le1205/768\lt 8/5$ on the full interval. Indeed by reflection use $[0,1]$. Split into 16 equal parts. Each cardinal polynomial has constant sign in each open part since all positive nodes lie on cuts. The [rational replay](mixed_ball.py) converts the sum on each part to degree-four Bernstein coefficients whose largest value is $1205/768$. The Bernstein basis is nonnegative and sums to one.

Fix z and a transverse direction. Parametrize the corresponding chord by $-1\le t\le1$, with zero at its midpoint. W is constant on this chord and R is quadratic. For $0\le t\le1$,

```math
R(t)=\tfrac12(t^2+t)R(1)+\tfrac12(t^2-t)R(-1)+(1-t^2)D(z).
```

The pure bound on the two ends is $L e$ with L from [the pole calculation](POLES.md). Therefore $|R(t)|\le [t L+(1-t^2)8/5]e\le L e$, since $L\gt 16/5$. Reverse the chord for negative t. No inverse gap appears. A ratio needs a verified reference floor at the requested input. The [pure reference bound](REFERENCE_FLOOR.md) on $|Q_B-r^2|$ extends to the whole ball with unchanged constant. Through each interior point move along a nonzero direction annihilating both real and imaginary linear parts of $\operatorname{tr}(\rho B)$. The line reaches the sphere with the same reference amplitude.

## Why the interior matters

There is a pair for which one mixed discrepancy exceeds **every** pure one by a factor of at least $1297/797\gt 1.62$. This is a synthetic control. It compares maxima on the ball and sphere and does not assert that the 25-node factor fails on the ball.

With Pauli matrices X,Y,Z choose

```math
A=(17I+16X+14iY)/72,\quad B=(14I+29X+29iY)/72,\quad U=(\sqrt{13}I+i\sqrt{12}Z)/5.
```

The triangle inequality makes A and B contractions. U is unitary and $W=(13+12z^2)/25$. For a pure input let $v=x^2+y^2=1-z^2$. Then $x^2\le v\le1$ and

```math
25\cdot72^2 R=2325-6700x+1500x^2-13773v+9744xv+10092v^2.
```

The Hessian determinant is negative, so both extrema are on $v=x^2$ or $v=1$. On each boundary split $[-1,1]$ into eight equal pieces. Every degree-four Bernstein coefficient has magnitude at most 3188 and equality occurs at $x=v=1$. Yet at the mixed input $(x,y,z)=(1/3,0,0)$ the same scaled discrepancy is 5188.

Run **python3 -IBS mixed_ball.py** for the interpolation bound and exact control.
