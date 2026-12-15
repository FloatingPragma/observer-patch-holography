# Can any fixed binary report reconcile the marker responses?

**2a · Observer comparison.** On the [nine holders](spot_metric.json), keep
the full terminal position at cut 12 from an unmonitored launch at cut 1.
G and H disclose one extra bit. It can report their initial exchange sign
or their [same versus different lottery](relay_entropy.md), with any fixed
binary noise independent of the terminal record and focus. At the pilot
centre and calibrated unprobed GH odd rate \(s=1/3\), every informative
choice separates marker 4 at zero GH flux from each other setting. This
holds even if each experiment chooses its own bit and noise.

The measured quantity is the [extra information from the report](first_rank.md).
For its metric \(g\), order the three generalized eigenvalues of
\((\partial_s g,g)\). Divide the smaller adjacent gap by the full span.
Any fixed invertible change of frame, changing isotropic unit and smooth
source regraduation with nonzero derivative preserve this ratio, since they
act on the eigenvalues by a [common affine transformation](matched_gains.md).

| Marker | Initial GH flux | Gap ratio for either class of reports |
|---|---:|---:|
| 4 | 0 | (.05, .18) |
| 4 | 6 | (.21, .33) |
| 5 | 0 | (.22, .43) |
| 5 | 3 | (.19, .35) |

## Two ways of marking the same trial family

Write \(t=s-1/3\). At the reference let \(P_i\) be the probability of
position \(i\), \(u_i=(\partial_s P_i)/P_i\), and \(a_i=d u_i\), where
\(d\) varies the three focus coordinates. The two conditional position
laws are \(P_i(1+Su_i)\). Their offsets \(S\) and prior are

\[
 S\in\{-1/6,1/b\},\qquad \Pr(S=1/b)=(t+1/6)/(1/b+1/6).
\]

For \(b=3\) this is the even and odd decomposition, odd probability
\(1/3+2t\). For \(b=12\) it is the four-basis preparation lottery,
different probability \(w=2/3+4t\). The distinct-name mixture has odd
weight one half. Thus the report “different” given even has probability
\(w/(2-w)\). Freezing that probability at its central value changes the
derivative. The two rectangles below keep the two constructions separate.

Pass \(S\) through a fixed binary channel. Relabel its outputs so that the
reference posterior means are \(x\leq0\leq y\). They belong to
\([-1/6,0]\times[0,1/b]\). For an informative report both inequalities
at zero are strict. A blind report supplies zero extra information.

For a report with prior \(L\) at the reference and posterior mean \(z\),
the joint frequency of the report and position \(i\) is

\[
 J_{zi}(t)=L P_i\{1+zu_i+t[6bz+(1+(6-b)z)u_i]\}.
\]

Indeed each latent class is reweighted by \(1+6bSt\), and at the two
endpoints \(6bS^2=1+(6-b)S\). The log derivative of the joint frequency
is \(6bz+\alpha(z)u_i/(1+zu_i)\), where \(\alpha(z)=(1+6z)(1-bz)\).

## Proof over both rectangles

Let \(P_i(t)=P_i(1+t u_i)\). The extra Fisher term from one terminal bin
is the outer square of \(J_{yi}dJ_{xi}-J_{xi}dJ_{yi}\), divided by
\(P_i(t)J_{xi}J_{yi}\). In the numerator the vector is
\(L_xL_y P_i^2(x-y)(1+6t)(1-bt)a_i\). Thus the reference metric has
weights \(w_i=P_i/[(1+xu_i)(1+yu_i)]\) on \(a_ia_i^T\), up to a common
positive factor \(L_xL_y(x-y)^2\). The fractional derivative of each
weight, including that factor, is

\[
 2(6-b)-6b(x+y)-u_i
 -\frac{\alpha(x)u_i}{1+xu_i}-\frac{\alpha(y)u_i}{1+yu_i}.
\]

Remove the common shift \(2(6-b)-6b(x+y)\) and divide by
\(D=1+\alpha(x)+\alpha(y)>0\). The resulting pencil uses weights
\(w_i\) and \(w_i T_i\), with

\[
 T_i=-u_i+\frac{u_i^2}{D}
 \left(\frac{x\alpha(x)}{1+xu_i}+\frac{y\alpha(y)}{1+yu_i}\right).
\]

This rescaling extends continuously to the blind edges. A nearly blind
channel can require arbitrarily precise frequencies to detect the extra
information.

The [certificate](fixed_shapes.py) uses only first spatial derivatives from
the [fourteen calibrated settings](source_metric.json). Arb checks
\(-3<u_i<6\), strict positivity of the reference Gram determinant and
opposite determinant signs at both ends of each of three disjoint root
brackets. Each test encloses a whole rectangle, quartered when a sign is
unresolved. Three disjoint brackets exhaust the cubic. For ordered roots
\(l,m,r\), the fraction \((m-l)/(r-l)\) increases in \(m\) and decreases
in \(l,r\), giving the [reported bounds](fixed_shapes.json).
Simultaneous absolute errors of \(2\times10^{-10}\) per input frequency
and \(10^{-8}\) per squared launch norm are allowed. The [direct checks](test_fixed_shapes.py)
subtract the hidden Fisher matrix from the joint one for the ideal and
two noisy channels of each class, plus a blind control.

**2b · Limit.** No shared first-order shape follows from these fixed
comparators. The argument excludes neither a different observable nor a
physically calibrated source-dependent anisotropic response. It assumes
the specified source mixtures and full terminal positions, and establishes
no gravitational area. The [curvature sign test](fixed_label.md) concerns
a different quantity on the same records.
