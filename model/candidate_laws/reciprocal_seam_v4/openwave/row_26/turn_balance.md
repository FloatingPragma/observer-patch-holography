# Two pooled moments of the turn

**C can test a whole band without fitting a curve for the pull.** Use the independently weighed pulse and [angular slopes](turn_slope.md). A randomized choice of dispersion at each station makes the mean depend only on free fall. The second moment tests whether the spatial response agrees and whether different radii compensated one another.

[Finite implication in Lean](TurnBalance.lean) · [Local wave settings](turn_pitch.md) · [Fixed-volume conversion](shell_readout.md)

## 2a · Keep the setting for each pair of readings

Use the same matched pulse, blank and release section as in [the regional comparison](pressure_balance.md). Observer D weighs E, C compares the enclosing regions, and Inner, Outer and intermediate stations record bearings relative to their local radial directions. Fix η separately, then freeze the target \(T=E/(4\eta)\). Weight the stations positively, summing to one, uniformly in \(x=1/q\) for a shell, \(q=\sqrt{1-r^2}\).

Put \(h=r^2/q^2\). Choose two calibrated dispersion factors \(a<1/h<b\). At factor α retain
\[
  X_\alpha=\frac{rq\,\delta L_\alpha}{g_\alpha},\qquad
  g_\alpha=1+\alpha(1-h)>0,\qquad
  u=\frac{1-ah}{g_a},\quad v=\frac{bh-1}{g_b}.
\]
Use a with probability \(v/(u+v)\), b otherwise. Pool the first and second moments M and K of X over settings and stations. Fixed trial allocations with these weights work too. To estimate K from noisy contrasts, multiply **independent unbiased estimates at the same station and setting**. Redrawing the setting before the second estimate would erase precisely the spatial test. Carry misses, finite arc and drive errors, alignment, and calibration uncertainty separately.

## 2b · What the two numbers imply

Use the [common optical and release law](turn_slope.md) at fixed α. Write \(D(r)=-r^2\delta(d^2r/d\tau_{\rm body}^2)\) and \(m=-r\,\delta F/2\). The linearized turn gives \(g_\alpha X_\alpha=m+\alpha(D-hm)\). Thus \(X_a=D+u(m-D)\), \(X_b=D-v(m-D)\). With angle brackets denoting just the radial average,
\[
 M=\langle D\rangle,\qquad
 K-2TM+T^2=\left\langle (D-T)^2+uv(m-D)^2\right\rangle .
\]
Hence **\(M=T,\ K\le T^2\)** force \(D=m=T\) at every positively weighted station. The pull change is inward by \(E/(4\eta r^2)\) for positive E. For continuous profiles the same proof with full-support sampling fixes the whole band. A finite grid needs its own interpolation or quadrature bound.

With the independently identified proper-volume relation \(\Delta V=4\pi\Delta x\langle m\rangle\) and field reading \(\Delta W=\pi E\Delta x\), this gives \(\Delta W-\eta\Delta V=0\). Equivalently the two rims agree on \(r(\delta S+\eta\delta A)/(2q)\) at fixed volume. **A common offset remains.** One independent balance at one rim would set it to zero throughout the covered band. This comparison on a source direction does not prove the [stationarity condition on all admitted tangents](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L55-L65) or its local small-ball hypotheses.

**Controls.** If \(D=T\) and \(m=0\), the mean passes but the excess is \(T^2\langle uv\rangle\). If \(D=m=T\pm d\) on two equally weighted stations, both band means pass but the excess is \(d^2\). If the true excess is at most B, the weighted root mean square errors on D and m are at most \(\sqrt B\) and \(\sqrt{(1+1/c)B}\) where \(0<c\le uv\). The latter follows by completing the square. At a single station divide these bounds by the square root of its weight. At fixed T the allowance on the excess is \(\epsilon_K+2|T|\epsilon_M\).

The [two local settings](turn_pitch.md) 3 and 15 bracket the target strictly only for \(1/4<r<1/2\). At either endpoint one weight vanishes. Continuity from the interior suffices on a continuum. For discrete endpoints, proposed factors \(9/4,30\) would give \(u\ge1/10,\ v\ge1/29\) on the closed band, so the spatial error factor is at most \(\sqrt{291}\). Both crossings exist in the supplied charged dispersion by continuity, and would require fresh calibration. No current v4 observation supplies these angular responses on the compact field. Independent clock and ruler transfer, source identity, fixed dispersion free of refractive gradients, common probe geometry and the unfitted area coefficient remain physical premises.
