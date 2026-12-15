# More answers cannot reconcile the two zero-flux markers

**2a · Observer comparison.** At cut 1 let G and H choose either [the exchange sign or the binary preparation lottery](source_sign.md). They issue an arbitrary randomized report of that single choice. Keep every trial, withhold the report during the release and disclose it alongside the nine terminal positions at cut 12. Use the extra spatial Fisher information from this disclosure at the reference launch. With initial GH flux zero, **every informative fixed report separates the two markers**, even with different channels, different source choices and arbitrarily many answers.

| Marker | Smaller adjacent gap divided by full span |
|---|---:|
| 4 | (.058, .191) |
| 5 | (.211, .441) |

The gaps are between the three ordered generalized eigenvalues of \((\partial_s g,g)\). Their ratio [removes](matched_gains.md) fixed invertible changes of frame, drifting isotropic units and any smooth regraduation of the dial with nonzero derivative. There is no need to measure curvature for this comparison.

The [interval certificate](all_labels.json) uses [fourteen launches](source_metric.json), with simultaneous absolute errors up to \(2\times10^{-10}\) per raw probability and \(10^{-8}\) per squared launch norm. It assumes the same calibrated unmarked source variable \(t=s-1/3\), launch family and position readout as [the binary test](fixed_shapes.md). The bounds concern the input probabilities. A nearly blind channel may require arbitrarily many trials to resolve its added information. A blind channel gives zero metric.

## One calculation for every alphabet

Use \(b=3\) for the sign and \(b=12\) for the lottery. Denote the binary source by \(S\in\{l,r\}=\{-1/6,1/b\}\) with mean \(t\). Write \(q=6-b\), \(e=6b\). For a terminal probability \(P\) at the reference, write \(u=\dot P/P\) and \(a=du\), where the dot varies \(t\) and \(d\) varies the three launch coordinates. The conditional position laws \(P(1+Su)\) are fixed.

Let a report have reference probability \(L\) and reference posterior mean \(z=E[S\mid\text{report}]\). Its channel is independent of launch coordinates, dial and later outcomes given \(S\). Source weights change by the factor \(1+eSt\), and \(eS^2=1+qS\). Thus its posterior probability after seeing this terminal position is

\[
 f(t)=L\frac{1+zu+t[e z+(1+qz)u]}{1+tu},
 \qquad df=Lz\frac{1+qt-et^2}{(1+tu)^2}a.
\]

Sum \(P(1+tu)\,df\,df^T/f\) across reports and positions. At zero, dividing both \(g\) and \(\dot g\) by the **same fixed** positive \(\sum Lz^2\) gives a pair of weighted sums of \(Paa^T\), with coefficients \(E_\nu G\) and \(E_\nu H\) respectively. Here \(\nu\) is the law of \(z\) reweighted by \(z^2\), and

\[
 G=(1+zu)^{-1},\qquad H=\frac{2q-3u+(qu-2u^2-e)z}{(1+zu)^2}.
\]

The argument extends to a general measurable report by conditional expectation and integration. All denominators stay uniformly positive near the reference since \(|u|<1.2\). The following bound even allows **every** probability law \(\nu\) on \([l,r]\).

## Two distributions bound the whole family

Write \(m=E_\nu z\), \(v=\mathrm{Var}_\nu z\). Subtract \(A=2q-em\) from the eigenvalues and divide by \(T=3+qm-e(m^2+2v)\). Their gap ratio stays fixed. Since \(0\le v\le(m-l)(r-m)\), completing the square gives \(7/8\le T\le25/8\).

For each position bound
\[
 R_u=\frac{E_\nu H-A E_\nu G}{T E_\nu G}.
\]
To compare it with any \(|\lambda|\le2\), set \(J=A+\lambda T\). The third derivative in \(z\) of \(H-JG\) equals \(6u^2/(1+zu)^5\) times
\[
 -3e+(J-5q)u+6u^2+zu[(J-q)u+2u^2+e].
\]
This bracket is negative for both choices by the triangle inequality, using \(|J-q|\le |q|+e\max(|l|,r)+25/4\). The code verifies the bound.

Write \(v=t_* (m-l)(r-m)\) with \(0\le t_*\le1\). Take the two laws of mean \(m\) on pairs
\[
 (y,z)=(l,m+t_*(r-m))\quad\text{or}\quad (r,m+t_*(l-m)).
\]
Both share the first two moments of \(\nu\). The quadratic interpolating \(H-JG\) at \(y\) and matching both value and first derivative at \(z\) is an upper bound for \(y=l\) and a lower bound for \(y=r\). The error has the sign of the third derivative times \((x-y)(x-z)^2\). Integrating the quadratic uses only those moments, so testing both laws suffices. Degenerate supports follow by continuity.

For either pair put \(w=y+z-m\), \(X=(1+wu)(1+yu)(1+zu)\). Direct substitution gives
\[
 R_u=\frac{(em-3u)X+(u^2-qu-e)(m+2yzu+w yzu^2)}{TX}.
\]
Both polynomials have degree at most four in \(m\) and three in \(t_*\). The [calculation](all_labels.py) converts each to Bernstein coefficients on a four-by-four partition. Each denominator coefficient is positive. The ratio is therefore a convex average of coefficient ratios. This encloses both laws within \((-2,2)\), validating the comparison above with the two outer bounds as thresholds.

## From each position to a common shape

At each proposed eigenvalue bracket end \(x\), the normalized matrix difference is \(\sum Paa^T E_\nu G (R_u-x)\). For a lower bound on eigenvalue \(j\) in increasing order, bound each scalar coefficient from below, using also the endpoint bounds on \(G\). Each outer product is positive semidefinite. The certificate verifies positive leading minors on the last \(4-j\) axes in the fixed conditioned frame, counting from one. For the upper bound, negate the difference and test the first \(j\) axes. The min-max principle gives the [three brackets](all_labels.json). For ordered roots \(x<y<z\), \((y-x)/(z-x)\) increases in \(y\) and decreases in \(x,z\), giving the stated gap bounds. A [four-answer control](test_all_labels.py) recomputes the two tensors from the joint probabilities.

**2b · Scope.** These bounds test calibration of the added information. They leave open a different physical metric, source-dependent changes of directional response, joint access to extra launch data, and instruments whose reporting rule changes with the source. They make no inference about gravitational curvature from the location probabilities alone.
