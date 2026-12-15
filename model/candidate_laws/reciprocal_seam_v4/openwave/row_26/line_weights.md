# Can the whole delay record reveal a changing area?

**A complete return summed this way stays fixed even with unequal station
clocks.** This holds if each clock calibration stays fixed across the
[matched preparations](matched_sources.md). Raw returns can still change.

## 2a · Recover a line from finitely many delays

Use the [nine holders' flag comparisons](visible_modes.md) from the mark
before DG, on fresh copies at whole sweeps of five continuing records.
Keep the same eight independent centred flags X throughout. On the finite
space they generate under the symmetric sweep T, write
\(T=\sum_λ λP_λ\). The real inner product changes with the preparation ρ.
Every allowed preparation is stationary and strictly positive on the same
42-dimensional singlet support. Thus T is self-adjoint in every such inner
product on the same quotient. Its spectral projections are fixed polynomials
in T. The dimension d of the visible space need not be 42.

At delay j the symmetrized return matrix is
\(X^* T_j(T) X\), with the adjoint taken in that preparation and
\(T_j(\cos θ)=\cos(jθ)\). Given L distinct visible cosines, delays
0 through L−1 suffice to recover each matrix
\(W_λ=X^*P_λ X\). Expand the degree L−1 Lagrange selector for λ in those
Chebyshev polynomials. This is an exact identifiability statement given
the lines, without a precision guarantee or a claim of enough archived stops.

At a line normalize the probes \(Y=P_λ X\) to count each resolved direction
once. Specifically use \((YY^*)^{-1/2}Y\) on their span. Its Gram matrix is
\(W_λ^+W_λ\), the orthogonal projector on the complement of
\(\ker W_λ=\ker Y\) in probe coordinates. That kernel is independent of ρ.
Thus every diagonal entry \(p_{λi}\), called the leverage of probe i at λ,
is fixed. It lies in [0,1] and the entries sum to the line multiplicity.
This uses the particular fixed probe list and normalization.

Equivalently average the operators \(T_j(T)XX^*T_j(T)\) over all delays
in the Cesàro limit. Cross terms average to zero. Each line gets
\(c_λYY^*\), with \(c_λ=1/2\) except 1 at either endpoint. Normalizing
by the inverse square root of this average cancels \(c_λ\) when the
squared contributions are averaged again. This gives the same leverages.

## 2b · What proper frequency changes

Supply a positive proper duration \(τ_i\) per sweep at each station,
constant over the record, and one fixed branch \(\cos ω_λ=λ\).
The proposed sum is
\[
 H(s)=\sum_{λ,i}p_{λi}\exp[-sω_λ^2/τ_i^2].
\]
For fixed durations H is independent of the matched source. If they change,
a change in H can occur even with identical line weights. Since
\(z e^{-z}\le 1/e\), both the derivative and the finite difference obey
\[
 |δH|\le (2d/e)\max_i |δ\log τ_i|.
\]
This bounds a clock calibration error too. For any fixed finite d, H ≤ d,
so \((4πs)^{3/2}H\to0\) and \(sδH\to0\) for bounded rate changes.
The [area limit](proper_trace.md) needs a spatial refinement first.
Time-filtered probes need no spatial localization to satisfy this proof.
Identifying them with proper cells, assigning branches or allowing a
different boundary or support would require separate evidence.

[Exact control](test_line_weights.py) uses three probes, four lines and six
real coordinates. Two positive inner products yield identical zero-delay
records and different next returns. Line recovery and a full period of
delay normalization give identical leverages. Removing support loses one
coordinate. Unequal clocks preserve the equality, while changing their
rates shifts H within the bound. This is a mathematical control.
