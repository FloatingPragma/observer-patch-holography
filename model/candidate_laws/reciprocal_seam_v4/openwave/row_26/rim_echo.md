# Two echo averages that would determine the Newton limit

**Each sender times a light return on its own clock.** With calibrated sampling on spherical rims and the two local entropy bounds, two averages of those records would suffice to predict the extra free fall at every intermediate radius. Each average uses a family of observations. Two isolated echoes cannot do this.

[Finite implication in Lean](RimEcho.lean) · [Echo coefficients](rim_series.md) · [Predictions](rim_echo.json) · [Calculation](rim_echo.py) · [Checks](test_rim_echo.py) · [Error limits](rim_error.md) · [Full timing test without either sign](rim_threshold.md)

## 2a · What observers would compare

D determines the energy E of [one compact pulse](shell_readout.md). Inner can test its shape by [two field questions](interval_memory.md). On the supplied scalar preparation the difference of the two weighted central entropy responses is \(\Delta W=\pi E\Delta(1/q)\), \(q=\sqrt{1-r^2}\). Use common horizon units on a de Sitter reference. Fix the positive area gain η independently. The predicted strength is
\[
 T=\Delta W/(4\pi\eta\,\Delta(1/q))=E/(4\eta).
\]
Neither echo average uses E or η in its definition. The independently measured strength would have to follow from v4 to count as an unfitted value.

Between Inner \(u=1/4\) and Outer \(v=1/2\), every home selects a respondent uniformly in solid angle on its own rim. Use the direct reciprocal path. Record half the turn-corrected elapsed time τ on the sender's calibrated writes or modular clock. Retain misses. Check that coverage, units and timing survive a change of source. No two clock origins need agree. Work in a smooth stationary spherical neighbourhood of the paths, with the same metric for light, clocks and unforced motion. Trim the time window at each interior radius so the chord stays in the empty collar. At the inner endpoint every nonzero direct chord dips inside the rim. Use continuity there. Both integral weights vanish at the endpoints. A single instant of time symmetry is insufficient.

From the [short-return law](rim_series.md) the cumulative probability begins as
\[
 \Pr(\mathrm{return}\le\tau)
 =\frac{\tau^2}{4r^2}+\frac{p-1}{48r^4}\tau^4+
  \frac{j}{1440r^6}\tau^6+O(\tau^8).
\]
Use the first term to match areal radii on the two arms. Set \(P=\delta p,\ J=\delta j\) there. Use exact coefficients on the two arms before varying, or prove uniform first-variation control of the remainder. The following are predictions for **η times each average**, in the same preparation units as the central entropy readings.

| Pulse half width | First | Second | Required η times the proper volume change from Inner to Outer |
|---|---:|---:|---:|
| 1/80 | 3.550542 | 3.550542 | 5.439086 |
| 1/160 | 7.101083 | 7.101083 | 10.878172 |

The pulse and smooth geometry are effective constructions. Registered v4 has [source comparisons](outside_words.md) and [calibrated contacts](../row_27/fork_ticks.md). No common pulse and rim records or absolute η have been established. Even exact agreement at a [finite set of launch angles](rim_resolution.md) on a single rim can hide a change in its area.

## 2b · Extract the averages without differentiating measured data

Write \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\) and \(h=1-r^2\). At the reference \(N=\sqrt F=q\). Define \(m=-r\,\delta F/2\) and \(D=-r^2\delta(d^2r/d\tau_{\rm body}^2)\) at release from rest. With \(da=dr/(N\sqrt F)\) and \(f=r/N\), the echo expansion gives
\[
 p=(df/da)^2,\quad H=f\,d^2 f/da^2=\frac{r\sqrt F}{2\sqrt p}\partial_r p,\quad
 j=4p^2-5p+1-3pH .
\]
Use the positive branch of \(df/da\) continuing from the blank. Differentiate these relations and the rest acceleration \(-F\partial_r\log N\). The [symbolic check](test_rim_echo.py) varies the two metric functions independently. The result is
\[
 m=\frac{h^3}{3r}J-\frac{h^2(6+7r^2)}{6r}P+\frac{h^3}2\partial_rP,\qquad
 D=-\tfrac12rhP-(2-1/h)m .
\]
For smooth weights A,B vanishing at the ends, set \(U=A-(2-1/h)B\). Integration by parts gives
\[
 \mathcal M(A,B)=\int_u^v (A m+B D)\,dr=
 \int_u^v\left[\frac{h^3U}{3r}J-
 \left(\frac{h^2(6+7r^2)U}{6r}+\frac{(h^3U)'}2+\frac{rhB}2\right)P\right]dr .
\]
Only prescribed weights are differentiated on the right. Use \(L=v-u,\ x=(r-u)/L,\ w=6x(1-x)/L,\ C=25/9,\ \lambda=Lx(1-x)/(4Cr)\). Take
\[
 M_1=\mathcal M(2(1-x)w,0),\qquad
 M_2=\mathcal M((1-\lambda)w,\lambda w).
\]
Both read a constant pair \(m=D=c\) as c. Uniform absolute errors \(e_P,e_J\) cost at most \(6e_P+e_J\) and \(5e_P+e_J\) respectively by interval integration. Include radial matching, timing, sampling, source and calibration errors separately.

## Why these two numbers suffice

Use [the OPH small-ball comparison](three_rims.md#2b--the-implication) throughout the empty collar. The first variation of matter entropy plus η times the **whole** proper area at fixed proper volume must be nonpositive at the blank, both at rest and for a radial speed 3/5. The exterior stress, regularity and small-ball limits there are required. The two signs then give \(m'\ge0,\ Q=D-m+Crm'\ge0\).

**Test \(M_1\ge T\) and \(M_2\le T\).** Put \(b=3x^2(1-x)^2\). Since \(b'=(1-2x)w,\ b=2Crw\lambda\) and b vanishes at the ends,
\[
 0\ge M_2-M_1
 =\int_u^v\left(\tfrac b2 m'+w\lambda Q\right)dr\ge0 .
\]
Both weights are positive inside. Continuity gives \(m'=0,\ Q=0\), hence \(m=D=T\) and
\[
 \delta\ddot r=-T/r^2,\qquad
 \delta V=4\pi T\,\Delta(1/q),\qquad
 \eta\,\delta V=\Delta W .
\]
This is the paired fixed-volume balance after the [change of rim](shell_readout.md). It need not imply stationarity of each interior separately. The [Lean proof](RimEcho.lean) checks the coefficient inversion, weight identities and the implication for calibrated running integrals. The ray expansion, physical calibration, entropy signs and existence of those integrals are separate inputs. With common uncertainty e below \(T/379\), the [finite error result](rim_error.md) still forces a positive mean inward coefficient on the middle third.

## Independent light and clock predictions

If the exact test succeeds, the same stationary response predicts [two bearings and the interval between replies](../row_27/rim_bearings.md) for outward signals. Both receiving homes can stay fixed. Inner adjusts the aim and includes the launch readings in the comparison. This is an independent test of the common geometry. The finite uncertainty bound on mean release does not suffice for this pointwise prediction.

## What can go wrong?

* Both averages equal one on a unit response. A synthetic geometry with \(D=0,\ m=1+.12311536\ldots(x-2/5)\) gives the same two averages. It fails the moving sign. Taking \(m=1-(x-2/5),\ D=m+2Cr/L\) passes the moving sign and both averages but fails the rest sign.
* A change in the clock function alone can reproduce the entire quartic response of unit mass. The sixth coefficient distinguishes it. The resulting averages are 0 and .02241327.
* Let \(z=\sin^2(\theta/2)\). A change in respondent density by \(t\alpha z^2\) near zero, normalized elsewhere, adds \(t\alpha\Pr(\mathrm{return}\le\tau)^3/3\) to the short-time cumulative probability. At fixed geometry J shifts by \(15\alpha/2\) while the two lower coefficients stay fixed. Check uniform angular coverage on each arm.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rim_echo` from the repository root.
