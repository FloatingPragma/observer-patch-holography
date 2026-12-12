# How close can the three optical comparisons come?

At observer 22 even the most favourable common price and volume leave a
relative residual **between 9.56% and 9.57%**. This compares the lengths of
two three-component vectors, one entry per vacancy priority. It does not
bound each component separately.

For the [three preparations](DESIGN.md) use the closed contacts in order
9, 23, 28. In preparation $j$ the accepted word counts are seven at $j$
and 49 elsewhere. Vary only the mask probabilities by a common nonzero
tangent $d$ with $\sum_i d_i=0$. The mask entropy derivative is
$(\ln 7)d_j$. The derivative of mean marked optical area is $(Ad)_j$,
where $A_{ji}$ is the positive root of the recorded optical square for
closing $i$ in preparation $j$. One positive entropy density and any
single positive area conversion give a common price $t$ in units of
$\ln 7$. The residual relative to the entropy derivative is

$$
\frac{\|(I+tA)d\|_2}{\|d\|_2}.
$$

A common volume vector $v$ imposes $v^\top d=0$. A nonzero such tangent
always exists because there are at most two independent linear constraints.
The lower bound holds on the entire zero-sum plane, so it holds for every
choice of this volume.

## Exact arithmetic

The [check](price.py) rounds each area down to a multiple of $10^{-5}$,
checking both endpoints by squaring. Write $A_0$ for this matrix. Its
operator error is at most its Frobenius error, at most $3/10^5$ for nine
entries. Put $M=I+tA_0$ and take the columns of $B$ to be $(1,0,-1)$ and
$(0,1,-1)$. The two leading principal minors of

$$
B^\top\left[M^\top M-(0.0956+3t/10^5)^2 I\right]B
$$

are rational polynomials of degree two and four. Each is positive at zero
and has no real root by exact root counting. Positive definiteness and
the triangle inequality give the strict lower bound for all $t\ge0$.
For the upper bound use $t=5/16$, $d=(7,-25,18)$ and $v=(1,19,26)$.
Direct rational comparison with $(0.0957-3t/10^5)^2\|d\|_2^2$ bounds
$\|Md\|_2^2$ from above. This example supplies a volume solely to check
sharpness. A minimum exists. On the zero-sum plane,
$-d^\top A d=\sum_i (D_i-S_i)d_i^2$ with all three gaps strictly
positive. The residual thus grows uniformly at large $t$ on the unit
circle, and at zero price it equals one.

Observer 59 and the marked wave weights both permit exact cancellation
at a common positive price. At 22, separate area factors per contact
would also escape the bound. Multiplying column $i$ by
$1/(D_i-S_i)$, with $S_i$ the diagonal and $D_i$ the off-diagonal
reading, gives cancellation at $t=1$ on the plane of fixed mean
$v_i=D_i/(D_i-S_i)$. Such factors and volumes need independent evidence.
The bound assumes the same accessible tangent across preparations and
the exact area squares in [the receipt](readings.json). It covers root
rounding only. It establishes neither a proper spatial rim nor a
gravitational coupling.

Run from the repository root with the project Python environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim
python "$d/price.py"
python -m pytest -q "$d/test_price.py"
~~~
