# The same 25 scans certify the reference floor within a factor of two

On the [25 clock preparations](VISIBILITY.md#records-and-test) let Bo measure the squared reference contrast $Q_B$. For a proposed constant $r^2$, suppose every reading differs from it by at most $\chi_0$ on one simultaneous confidence event. On every pure preparation in that plane,

```math
|Q_B-r^2|\le 1.99055120425 \chi_0.
```

The factor 2 is convenient. Rounding down to 1.99 would fail even for a contraction. This is a conditional bound on the reference scan. It does not test the origin of a shift.

[Joint error bound](POLES.md#what-if-the-reference-varies) · [Exact optimum for all quadratics](SHARP_REFERENCE.md) · [Exact replay](reference_floor.py) with **python3 -IBS reference_floor.py** uses only integer and rational arithmetic.

## Uniform upper bound

Let P be any real quadratic on the unit sphere, M its largest absolute value and m the largest absolute value on the nodes. Use the feature row

```math
F=(1,x,y,z,xy,xz,yz,x^2-y^2,z^2).
```

Every coefficient is at most $2M$ in absolute value. Antipodal differences at the axes recover the linear terms. The three antipodal averages give the constant and last two coefficients by sums and differences. Differences of antipodal averages along $(e_i\pm e_j)/\sqrt 2$ give the mixed coefficients.

Write polar and azimuth angles as $\theta=\pi u/2,\ \phi=2\pi v/5$. It suffices to locate a maximum in the unit square after a symmetry. Rotation by $2\pi/5$ and $(z,\phi)\mapsto(-z,8\pi/25-\phi)$ permute the nodes and preserve the space. Use the transformed polynomial if needed.

In each angle separately P is trigonometric of degree at most two. Its second derivative at t equals the sum of the readings at $t\pm\pi/2$, minus $3/2$ times the reading at t and $1/2$ times the reading at $t+\pi$. Thus the second derivative has magnitude at most $4M$. Linear interpolation on an interval of length l incurs error at most $4Ml^2/8$. Interpolating in the two angles successively, on a square of side h in u and v the bilinear error is at most

```math
\tfrac12 M\pi^2(1/4+4/25)h^2 < 2.03 M h^2
```

for $M\gt 0$.

At each corner the replay approximates the feature row and the node rows to entrywise error $\eta=10^{-16}$. It expresses the approximate corner row as an exact linear combination of nine approximate node rows. The six lists of nine indices are witnesses found by numerical search. The check inverts each integer matrix exactly and verifies the inverse by multiplication. Use the smallest sum of absolute coefficients among these lists. Let b be the largest such sum among the four corners. Each corner value is bounded by $b m+18(1+b)\eta M$ by the coefficient bound.

Starting from the unit square, quarter a box unless

```math
b+[18(1+b)\eta+2.03h^2]K<K,\qquad K=1.99055120425 .
```

All 370 final boxes pass, using 483 distinct corners. At a maximum the interpolation inequality gives $M\le b m+[18(1+b)\eta+2.03h^2]M$, so $M\le K m$. The depth guard is an assertion, never an acceptance rule.

## Precision and controls

The integer scale is $D=10^{24}$. The replay bounds the error of its scaled pi by one unit using the alternating series in $\pi=16\arctan(1/5)-4\arctan(1/239)$. Reduce angles in units of pi to $[-1,1]$. The argument error costs at most two units. The cosine series through degree 40 has remainder at most $4^{42}/42!\lt 1/D$. Each of the twenty rounded terms costs less than one unit before propagation and less than 28 units including propagation to the sum, since the multipliers sum in magnitude to at most $\sum_{i=0}^{20}4^{2i}/(2i)!\lt 28$. Thus each sine or cosine costs less than 600 units. For the rings use $z^2=(35\pm2\sqrt{70})/63$ or zero. Taking scaled integer square roots costs less than two units on nonzero z since $|z|\gt 1/2$, and less than ten units on $\sqrt{1-z^2}$ since this exceeds 0.4. Each product of two unit-bounded numbers with errors at most e costs at most $2e+e^2+1/D$ after rounding. These estimates give much less than $\eta$ for every feature.

One explicit polynomial in the replay gives $M/m\gt 1.99055120424$ by evaluating it at one additional direction and allowing $\eta$ times the sum of absolute coefficients on each evaluation. This brackets the optimal factor for the entire quadratic space.

The reference is more restricted. In the routine **reference**, a and b are the integer coefficients on the identity and three Pauli matrices of the real and imaginary Hermitian parts of B, each divided by $4S$ with $S=10^{12}$. Their combined absolute sum before division is below $4S$, so B is a contraction. Take the independent proposed constant $r^2=1180132165540/(16S)$. Each squared linear form has error at most $3\eta$ times the square of its coefficient sum in absolute values. The reference example gives $M/m\gt 1.990507109$ for $P=Q_B-r^2$. This rules out the literal factor 1.99 for the two-sided bound. The witness exceeds the proposed reference at the test direction, so it does not rule out a tighter one-sided lower floor. The optimal constant restricted to references need not coincide with that of all quadratics.
